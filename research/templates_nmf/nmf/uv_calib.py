"""Calibración híbrida del UV de Ic-BL: forma CMFGEN + inclinación calibrada con datos (tareas A3–A4
del plan UV, 2026-12-18).

Modelo, bajo λ_J = 3300 Å en reposo (sobre λ_J el template no cambia):
    m_final(λ, t) = m_base(λ, t) + Δm(λ, t),   Δm = [c0 + c1·t + ε_obj] · x(λ)
    x(λ) = ln(λ_J/λ) / ln(λ_J/2600)   (0 en λ_J, 1 en 2600 Å; la misma ley de export_snana.uv_tilt)
m_base es el template con la forma UV de CMFGEN unida en λ_J (uv_prior.CMFGENLogShape) y
ε_obj ~ N(0, σ_int²) la dispersión intrínseca entre objetos. Δm > 0: UV más débil.

Observable por noche (misma noche ±1 d): residuo sin enrojecimiento
    y = [(m_UV − m_V)_obs − (m_UV − m_V)_mod] − k·[(m_B − m_V)_obs − (m_B − m_V)_mod],
    k = (A_UV − A_V)/(A_B − A_V)  (CCM89, R_V = 3.1, en λ de reposo),
que cancela distancia, normalización y polvo del huésped. Para SDSS (2005kr) V → r′ y B → g′.
Sin detección UV, y es una cota inferior (censura). Ajuste por máxima verosimilitud tipo Tobit con
peso igual por objeto; incertidumbres por bootstrap de objetos.

Uso (local):
    python nmf/uv_calib.py --data uv/icbl_uv_data.csv --sed-dir <NON1ASED r8u> \
        --cmfgen catalog/objects/raw/dessart20_cmfgen/cmfgen_dessart20.npz --models he9 he10 he11 he12 \
        --out-json uv/icbl_uv_calib.json --out-md uv/icbl_uv_validation.md
"""
import argparse
import dataclasses
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import optimize, stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "assemble"))
import export_snana as E  # noqa: E402
import uv_prior  # noqa: E402
from mw_extinction import a_lambda  # noqa: E402

C_AA = 2.99792458e18
LAM_J, REF = 3300.0, 2600.0
ERR_FLOOR = 0.03


def tilt_x(lam):
    lam = np.asarray(lam, float)
    return np.where(lam < LAM_J, np.log(LAM_J / lam) / np.log(LAM_J / REF), 0.0)


@dataclasses.dataclass
class UVCalib:
    c0: float
    c1: float = 0.0
    sigma_int: float = 0.0
    c2: float = 0.0                 # pendiente con la covariable de color (B−V en el máximo − cov_ref)
    cov_ref: float = 0.0
    t_min: float = -10.0
    t_max: float = 30.0
    c0_err: float = np.nan
    c1_err: float = np.nan
    sigma_int_err: float = np.nan
    c2_err: float = np.nan
    n_obj: int = 0
    n_points: int = 0
    note: str = ""
    eps_obj: dict = dataclasses.field(default_factory=dict)   # {sn: ε posterior por objeto} (object_eps)

    def dm(self, t, cov=0.0):
        """cov: covariable ya centrada (B−V − cov_ref); 0 sin covariable."""
        return self.c0 + self.c1 * np.clip(np.asarray(t, float), self.t_min, self.t_max) + self.c2 * np.asarray(cov, float)

    def to_json(self, path):
        with open(path, "w", encoding="utf-8") as fh:
            json.dump({k: (None if isinstance(v, float) and not np.isfinite(v) else v)
                       for k, v in dataclasses.asdict(self).items()}, fh, indent=1, ensure_ascii=False)

    @classmethod
    def from_json(cls, path):
        d = json.load(open(path, encoding="utf-8"))
        return cls(**{k: (np.nan if v is None else v) for k, v in d.items()})


def apply(ph, lam, flam, cal, draw=0.0):
    """Template con Δm(λ, t) = [dm(t) + draw·σ_int]·x(λ) bajo λ_J; flam (n_fase, n_λ)."""
    dm = (cal.dm(ph) + draw * cal.sigma_int)[:, None] * tilt_x(lam)[None, :]
    return np.asarray(flam, float) * 10 ** (-0.4 * dm)


class SedModel:
    """Magnitud AB monocromática (sin distancia) de un SED de SNANA en (fase, λ de reposo)."""

    def __init__(self, ph, lam, flam):
        self.ph, self.lam = np.asarray(ph, float), np.asarray(lam, float)
        self.lnu = np.log(np.clip(np.asarray(flam, float) * self.lam ** 2 / C_AA, 1e-300, None))

    def mag(self, t, lam_rest):
        t = float(np.clip(t, self.ph[0], self.ph[-1]))
        i = int(np.clip(np.searchsorted(self.ph, t), 1, self.ph.size - 1))
        f = (t - self.ph[i - 1]) / (self.ph[i] - self.ph[i - 1])
        row = (1 - f) * self.lnu[i - 1] + f * self.lnu[i]
        return float(-2.5 / np.log(10) * np.interp(np.log(lam_rest), np.log(self.lam), row) - 48.6)


def dered_residual(m_uv, m_b, m_v, l_uv, l_b, l_v, model, t):
    a = a_lambda(np.array([l_uv, l_b, l_v]), 1.0)
    k = (a[0] - a[2]) / (a[1] - a[2])
    y_uv = (m_uv - m_v) - (model.mag(t, l_uv) - model.mag(t, l_v))
    y_bv = (m_b - m_v) - (model.mag(t, l_b) - model.mag(t, l_v))
    return float(y_uv - k * y_bv)


def rejoin_cmfgen(ph, lam, flam, cmfgen, models, lam_join=LAM_J):
    """El SED con la forma UV de CMFGEN unida en lam_join (encima, el SED tal cual)."""
    lnu = np.log(np.clip(np.asarray(flam, float) * lam ** 2 / C_AA, 1e-300, None))

    def base(phases):
        x = np.atleast_1d(np.asarray(phases, float))
        return np.stack([np.interp(x, ph, lnu[:, k]) for k in range(lam.size)])

    shape = uv_prior.CMFGENLogShape(base, cmfgen, models, lam, lam_join=lam_join)
    return np.exp(shape(ph)).T * C_AA / lam ** 2


def read_library(sed_dir):
    """{nombre: (ph, lam, flam)} y pesos 1/V_max (params.csv)."""
    files = {}
    for ln in open(os.path.join(sed_dir, "NON1A.LIST")):
        p = ln.split()
        if len(p) >= 4 and p[0] == "NON1A:":
            files[int(p[1])] = p[3]
    pr = pd.read_csv(os.path.join(sed_dir, "params.csv"), dtype={"sn": str}).drop_duplicates("index")
    lib, w = {}, {}
    for r in pr.itertuples():
        f = os.path.join(sed_dir, files[r.index])
        f = f if os.path.exists(f) else f + ".gz"
        lib[r.sn] = E.read_sed(f)
        w[r.sn] = float(r.weight)
    return lib, w


def library_median(lib, w, ph=np.arange(-15.0, 120.01, 1.0)):
    """SED con la mediana ponderada (1/V_max) de ln F_ν entre las SED de la biblioteca, en una grilla
    común de fases (cada SED pesa 0 fuera de su propio rango de fases; no se extrapola)."""
    names = list(lib)
    lam = lib[names[0]][1]
    cube, wts = [], []
    for n in names:
        p, l, f = lib[n]
        lnu = np.log(np.clip(f * l ** 2 / C_AA, 1e-300, None))
        lnu = np.array([np.interp(np.log(lam), np.log(l), r) for r in lnu])        # misma grilla λ
        inside = (ph >= p[0]) & (ph <= p[-1])
        c = np.stack([np.interp(ph, p, lnu[:, k]) for k in range(lam.size)], axis=1)
        cube.append(c)
        wts.append(np.where(inside, w[n], 0.0)[:, None] * np.ones((1, lam.size)))
    cube, wts = np.array(cube), np.array(wts)
    o = np.argsort(cube, axis=0)
    ws = np.take_along_axis(wts, o, axis=0)
    cs = np.cumsum(ws, axis=0) / np.clip(ws.sum(axis=0), 1e-300, None)
    k = np.argmax(cs >= 0.5, axis=0)
    med = np.take_along_axis(np.take_along_axis(cube, o, axis=0), k[None], axis=0)[0]
    return ph, lam, np.exp(med) * C_AA / lam ** 2


REFS = {"Swift": ("V", "B"), "SDSS": ("r'", "g'"), "HST": ("V", "B")}


def residuals(data, models):
    """Una fila por punto UV (λ_rest < λ_J) con referencias óptica de la misma noche (±1 d)."""
    rows = []
    for (sn, survey), g in data.groupby(["sn", "survey"]):
        if sn not in models:
            continue
        model = models[sn]
        rv, rb = REFS[survey]
        det = g[~g["is_limit"]]
        v, b = det[det["filter"] == rv], det[det["filter"] == rb]
        if v.empty or b.empty:
            continue
        for r in g[(g["lam_rest"] < LAM_J) & (~g["filter"].isin([rv, rb]))].itertuples():
            jv = int(np.argmin(np.abs(v["mjd"].to_numpy() - r.mjd)))
            jb = int(np.argmin(np.abs(b["mjd"].to_numpy() - r.mjd)))
            if abs(v["mjd"].iloc[jv] - r.mjd) > 1.0 or abs(b["mjd"].iloc[jb] - r.mjd) > 1.0:
                continue
            m_uv = r.lim_ab if r.is_limit else r.m_ab
            lv, lb = float(v["lam_rest"].iloc[jv]), float(b["lam_rest"].iloc[jb])
            y = dered_residual(m_uv, float(b["m_ab"].iloc[jb]), float(v["m_ab"].iloc[jv]),
                               r.lam_rest, lb, lv, model, r.phase)
            a = a_lambda(np.array([r.lam_rest, lb, lv]), 1.0)
            k = (a[0] - a[2]) / (a[1] - a[2])
            ev, eb = float(v["err"].iloc[jv]), float(b["err"].iloc[jb])
            e_uv = 0.0 if r.is_limit else float(r.err)
            err = float(np.sqrt(e_uv ** 2 + ((1 - k) * ev) ** 2 + (k * eb) ** 2 + ERR_FLOOR ** 2))
            rows.append({"sn": sn, "filter": r.filter, "mjd": r.mjd, "phase": r.phase, "lam_rest": r.lam_rest,
                         "x": float(tilt_x(np.array([r.lam_rest]))[0]), "y": y, "err": err,
                         "is_limit": bool(r.is_limit)})
    return pd.DataFrame(rows)


def fit(d, phase_term=True, t_clip=(-10.0, 30.0), covariate=False):
    """Ajuste Tobit de (c0, c1, σ_int) con peso igual por objeto; con `covariate`, también c2 sobre la
    columna `cov` (B−V en el máximo, centrada)."""
    d = d[d["lam_rest"] < LAM_J]
    x = tilt_x(d["lam_rest"].to_numpy())
    y, e = d["y"].to_numpy(float), np.hypot(d["err"].to_numpy(float), ERR_FLOOR)
    t = np.clip(d["phase"].to_numpy(float), *t_clip)
    lim = d["is_limit"].to_numpy(bool)
    cov = d["cov"].to_numpy(float) if covariate else np.zeros(len(d))
    n_o = d.groupby("sn")["sn"].transform("size").to_numpy(float)
    w = len(d) / (d["sn"].nunique() * n_o)

    def nll(q):
        c0, c1, ls, c2 = q if covariate else (*q, 0.0)
        mu = (c0 + (c1 if phase_term else 0.0) * t + c2 * cov) * x
        s = np.sqrt(e ** 2 + (np.exp(ls) * x) ** 2)
        ll = np.where(lim, stats.norm.logcdf((mu - y) / s), stats.norm.logpdf(y, mu, s))
        return -np.sum(w * ll)

    x0 = [0.0, 0.0, np.log(0.3)] + ([0.0] if covariate else [])
    r = optimize.minimize(nll, x0, method="Nelder-Mead",
                          options={"xatol": 1e-5, "fatol": 1e-7, "maxiter": 8000})
    c0, c1, ls = r.x[:3]
    return UVCalib(c0=float(c0), c1=float(c1) if phase_term else 0.0, sigma_int=float(np.exp(ls)),
                   c2=float(r.x[3]) if covariate else 0.0,
                   t_min=t_clip[0], t_max=t_clip[1], n_obj=int(d["sn"].nunique()), n_points=len(d))


def object_eps(d, cal, grid=np.linspace(-8.0, 8.0, 3201)):
    """ε de cada objeto: media posterior con (c0, c1, σ_int) fijos y prior N(0, σ_int²), usando sus
    detecciones y cotas (misma verosimilitud Tobit que `fit`, sin covariable). Un objeto con solo cotas
    queda en la media del prior truncado por ellas. Devuelve {sn: ε} en mag a 2600 Å."""
    d = d[d["lam_rest"] < LAM_J]
    out = {}
    for sn, g in d.groupby("sn"):
        x = tilt_x(g["lam_rest"].to_numpy())
        y, e = g["y"].to_numpy(float), np.hypot(g["err"].to_numpy(float), ERR_FLOOR)
        lim = g["is_limit"].to_numpy(bool)
        mu = cal.dm(g["phase"].to_numpy(float))[None, :] * x + grid[:, None] * x
        ll = np.where(lim, stats.norm.logcdf((mu - y) / e), stats.norm.logpdf(y, mu, e)).sum(axis=1)
        ll += stats.norm.logpdf(grid, 0.0, cal.sigma_int)
        p = np.exp(ll - ll.max())
        out[str(sn)] = float(np.sum(grid * p) / np.sum(p))
    return out


def bootstrap(d, n=300, seed=0, **kw):
    rng = np.random.default_rng(seed)
    sns = d["sn"].unique()
    out = []
    for _ in range(n):
        pick = rng.choice(sns, sns.size)
        dd = pd.concat([d[d["sn"] == s].assign(sn=f"{s}#{i}") for i, s in enumerate(pick)])
        c = fit(dd, **kw)
        out.append((c.c0, c.c1, c.sigma_int, c.c2))
    return np.array(out)


def loo(d, **kw):
    """Residuo |y − Δm| de cada objeto con la calibración ajustada sin él (solo detecciones)."""
    rows = []
    for sn in d["sn"].unique():
        tr, te = d[d["sn"] != sn], d[(d["sn"] == sn) & (~d["is_limit"])]
        if te.empty or tr["sn"].nunique() < 2:
            continue
        c = fit(tr, **kw)
        cov = te["cov"].to_numpy(float) if kw.get("covariate") else 0.0
        pred = c.dm(te["phase"].to_numpy(), cov) * te["x"].to_numpy()
        rows.append({"sn": sn, "n": len(te), "med_abs_cal": float(np.median(np.abs(te["y"] - pred))),
                     "med_abs_sin": float(np.median(np.abs(te["y"]))),
                     "med_res_cal": float(np.median(te["y"] - pred)), "med_res_sin": float(np.median(te["y"]))})
    return pd.DataFrame(rows)


def bv_at_peak(data, max_phase=5.0):
    """{sn: B−V observado (V, B de la misma noche ±1 d) en la época más cercana al máximo,
    |fase| ≤ max_phase}. Para SDSS, g′ − r′. Incluye el polvo del huésped."""
    out = {}
    for (sn, survey), g in data.groupby(["sn", "survey"]):
        rv, rb = REFS[survey]
        det = g[~g["is_limit"]]
        v, b = det[det["filter"] == rv], det[det["filter"] == rb]
        best = None
        for r in b.itertuples():
            if v.empty:
                break
            j = int(np.argmin(np.abs(v["mjd"].to_numpy(float) - r.mjd)))
            if abs(float(v["mjd"].iloc[j]) - r.mjd) <= 1.0 and abs(r.phase) <= max_phase:
                if best is None or abs(r.phase) < best[0]:
                    best = (abs(r.phase), r.m_ab - float(v["m_ab"].iloc[j]))
        if best is not None and sn not in out:
            out[sn] = best[1]
    return out


def color_test(data, d, phase_term, n_boot, out_json):
    """Prueba con B−V en el máximo como covariable, frente al mismo subconjunto sin ella."""
    bv = bv_at_peak(data)
    dd = d[d["sn"].isin(bv)].copy()
    ref = float(np.median([bv[s] for s in dd["sn"].unique()]))
    dd["cov"] = dd["sn"].map(bv) - ref
    kw0, kw1 = dict(phase_term=phase_term), dict(phase_term=phase_term, covariate=True)
    c_sin, c_con = fit(dd, **kw0), fit(dd, **kw1)
    bs = bootstrap(dd, n=n_boot, **kw1)
    c_con.c0_err, c_con.c1_err, c_con.sigma_int_err, c_con.c2_err = (float(v) for v in bs.std(axis=0))
    c_con.cov_ref = ref
    c_con.note = "covariable: B−V observado en el máximo (|fase| ≤ 5 d), centrado en cov_ref"
    c_con.to_json(out_json)
    l0 = loo(dd, **kw0).set_index("sn")["med_abs_cal"]
    l1 = loo(dd, **kw1).set_index("sn")["med_abs_cal"]
    tab = pd.DataFrame({"sn": l0.index, "B−V": [round(bv[s], 2) for s in l0.index],
                        "sin color": l0.values, "con color": l1.reindex(l0.index).values})
    return ["", "## Prueba: color B−V en el máximo como covariable", "",
            f"{dd['sn'].nunique()} objetos con B−V a |fase| ≤ 5 d (mediana {ref:.2f}).", "",
            f"- Sin color: c0 = {c_sin.c0:+.2f}, c1 = {c_sin.c1:+.3f}, σ_int = {c_sin.sigma_int:.2f}",
            f"- Con color: c0 = {c_con.c0:+.2f} ± {c_con.c0_err:.2f}, c1 = {c_con.c1:+.3f}, "
            f"c2 = {c_con.c2:+.2f} ± {c_con.c2_err:.2f} mag/mag, σ_int = {c_con.sigma_int:.2f} ± {c_con.sigma_int_err:.2f}",
            "", "Validación dejando un objeto fuera (mediana de |residuo|, mag):", "", _md(tab), "",
            f"Mediana entre objetos: sin color {np.median(l0):.2f} · con color {np.nanmedian(l1):.2f} mag."]


def _md(df):
    try:
        return df.to_markdown(index=False, floatfmt=".2f")
    except ImportError:
        return df.to_string(index=False, float_format=lambda v: f"{v:.2f}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--add-eps", default=None, metavar="RESID_CSV",
                    help="solo agrega eps_obj (object_eps) al JSON --calib-in con los residuos CMFGEN ya "
                         "guardados (*_cmfgen.csv) y escribe --out-json; no reajusta")
    ap.add_argument("--calib-in", default=None)
    ap.add_argument("--data")
    ap.add_argument("--sed-dir")
    ap.add_argument("--cmfgen")
    ap.add_argument("--models", nargs="+", default=["he9", "he10", "he11", "he12"])
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-md")
    ap.add_argument("--n-boot", type=int, default=300)
    ap.add_argument("--covariate", choices=["none", "bv_peak"], default="none",
                    help="bv_peak: prueba con el color B−V observado en el máximo como covariable")
    a = ap.parse_args(argv)
    if a.add_eps:
        r = pd.read_csv(a.add_eps)
        r["is_limit"] = r["is_limit"].astype(str).str.lower().isin(["true", "1"])
        cal = UVCalib.from_json(a.calib_in)
        cal.eps_obj = object_eps(r, cal)
        cal.to_json(a.out_json)
        for k, v in sorted(cal.eps_obj.items(), key=lambda kv: kv[1]):
            print(f"{k:10s} ε = {v:+.2f}")
        return
    if not (a.data and a.sed_dir and a.cmfgen and a.out_md):
        ap.error("--data, --sed-dir, --cmfgen y --out-md son obligatorios salvo con --add-eps")
    data = pd.read_csv(a.data, dtype={"sn": str, "r8_name": str}, keep_default_na=False,
                       na_values=["", "nan", "NaN"])
    data["is_limit"] = data["is_limit"].astype(str).str.lower().isin(["true", "1"])
    data["r8_name"] = data["r8_name"].fillna("")
    lib, w = read_library(a.sed_dir)
    med = library_median(lib, w)
    raw_models, cm_models = {}, {}
    for sn, g in data.groupby("sn"):
        r8 = g["r8_name"].iloc[0]
        ph, lam, fl = lib[r8] if r8 in lib else med
        raw_models[sn] = SedModel(ph, lam, fl)
        cm_models[sn] = SedModel(ph, lam, rejoin_cmfgen(ph, lam, fl, a.cmfgen, a.models))
    res = {"r8u (relleno empírico)": residuals(data, raw_models),
           "CMFGEN he9–he12, sin calibrar": residuals(data, cm_models)}
    d = res["CMFGEN he9–he12, sin calibrar"]
    n_obj = d["sn"].nunique()
    phase_term = n_obj >= 5
    cal = fit(d, phase_term=phase_term)
    bs = bootstrap(d, n=a.n_boot, phase_term=phase_term)
    cal.c0_err, cal.c1_err, cal.sigma_int_err, _ = (float(v) for v in bs.std(axis=0))
    cal.note = (f"forma CMFGEN {'+'.join(a.models)} (plan B: Dessart+17 no es público); "
                f"{n_obj} Ic-BL; término de fase {'sí' if phase_term else 'no (< 5 objetos)'}")
    cal.eps_obj = object_eps(d, cal)
    cal.to_json(a.out_json)
    pec = {"2006aj", "2018gep"}
    cal_np = fit(d[~d["sn"].isin(pec)], phase_term=phase_term) if d[~d["sn"].isin(pec)]["sn"].nunique() >= 3 else None
    lines = ["# Calibración híbrida del UV de Ic-BL (A3–A4, plan UV)", "",
             f"Forma bajo 3300 Å: {cal.note}.", "",
             "Modelo: Δm(λ, t) = [c0 + c1·t + ε_obj]·x(λ), x = ln(3300/λ)/ln(3300/2600); Δm > 0 = UV más débil.", "",
             f"- c0 (Δm en 2600 Å a t = 0) = {cal.c0:+.2f} ± {cal.c0_err:.2f} mag",
             f"- c1 = {cal.c1:+.3f} ± {cal.c1_err:.3f} mag/d (t acotada a [{cal.t_min:.0f}, {cal.t_max:.0f}] d)",
             f"- σ_int = {cal.sigma_int:.2f} ± {cal.sigma_int_err:.2f} mag",
             f"- {cal.n_points} puntos UV de {cal.n_obj} objetos (incertidumbres: bootstrap de objetos, n = {a.n_boot})"]
    if cal_np is not None:
        lines.append(f"- Sin los peculiares (2006aj, 2018gep): c0 = {cal_np.c0:+.2f}, c1 = {cal_np.c1:+.3f}, "
                     f"σ_int = {cal_np.sigma_int:.2f} ({cal_np.n_obj} objetos)")
    lines += ["", "## Residuo y por objeto (mediana, sin calibrar; > 0 = UV observado más débil)", ""]
    per = []
    for name, rr in res.items():
        g = rr[~rr["is_limit"]].groupby("sn")["y"].agg(["size", "median"]).rename(
            columns={"size": "n", "median": name})
        per.append(g)
    tab = pd.concat(per, axis=1).loc[:, lambda t: ~t.columns.duplicated()].reset_index()
    lines.append(_md(tab))
    lines += ["", "## Validación dejando un objeto fuera (detecciones; mediana de |residuo| en mag)", ""]
    lo_cm = loo(d, phase_term=phase_term).rename(columns={"med_abs_sin": "CMFGEN sin calibrar",
                                                         "med_abs_cal": "híbrido (LOO)"})
    lo_raw = res["r8u (relleno empírico)"]
    raw_abs = lo_raw[~lo_raw["is_limit"]].groupby("sn")["y"].apply(lambda s: float(np.median(np.abs(s))))
    lo_cm["r8u"] = lo_cm["sn"].map(raw_abs)
    lo_cm.to_csv(a.out_md.replace(".md", "_loo.csv"), index=False, float_format="%.4g")
    lines.append(_md(lo_cm[["sn", "n", "r8u", "CMFGEN sin calibrar", "híbrido (LOO)"]]))
    m = lo_cm[["r8u", "CMFGEN sin calibrar", "híbrido (LOO)"]].median()
    lines += ["", f"Mediana entre objetos: r8u {m['r8u']:.2f} · CMFGEN sin calibrar {m['CMFGEN sin calibrar']:.2f} · "
                  f"híbrido {m['híbrido (LOO)']:.2f} mag.",
              f"Criterio del plan (A4): el híbrido debe bajar la mediana frente a r8u → "
              f"{'CUMPLE' if m['híbrido (LOO)'] < m['r8u'] else 'NO CUMPLE'}.", ""]
    if a.covariate == "bv_peak":
        lines += color_test(data, d, phase_term, a.n_boot, a.out_json.replace(".json", "_color.json"))
    open(a.out_md, "w", encoding="utf-8").write("\n".join(lines) + "\n")
    for name, rr in res.items():
        rr.assign(baseline=name).to_csv(a.out_md.replace(".md", f"_{'r8u' if 'r8u' in name else 'cmfgen'}.csv"),
                                        index=False, float_format="%.4g")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
