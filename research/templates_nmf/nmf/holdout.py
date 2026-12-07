"""SN retenidas: generalización del template a objetos que no entraron al ajuste (2026-12-06).

Por qué: `photcv.phot_cv` ya deja objetos fuera para estimar H, pero k, α y la referencia del
estiramiento se eligen con todos. Aquí el holdout es de punta a punta: cada partición (~20 % de los
objetos, estratificada por survey y número de bandas) se excluye de una corrida completa de
`run_grid.py` y después se mide, en magnitudes, qué tan bien la H de esa corrida reproduce la
fotometría de los objetos retenidos. El mismo protocolo se aplica a las 6 Ic-BL de V19
(Vincenzi et al. 2019) como base, para comparar.

Protocolo de cada objeto (igual que `photcv.score_object`): los puntos fotométricos se separan en
dos mitades alternadas en el tiempo dentro de cada banda; los coeficientes (NNLS con peso 1/σ²) se
ajustan con una mitad y el residuo Δm = −2.5 log10(modelo / dato) se mide en la otra, en puntos
con S/N ≥ 5.

Uso (en Leftraru, por SLURM: ajusta el GP de cada objeto retenido):
    python nmf/holdout.py split --objects nmf/out/icbl_full/r7/icbl/objects.csv \
        --variant bolstretch2 --n-folds 5 --out nmf/out/holdout_r7/folds.csv
    # entrenar: run_grid.py <opciones de r7> --exclude <base> <SN de la partición i>
    python nmf/holdout.py eval --run nmf/out/holdout_r7/fold0/icbl/bolstretch2_A \
        --folds nmf/out/holdout_r7/folds.csv --fold 0 --label nmf_holdout --v19 \
        --out nmf/out/holdout_r7/res_fold0.csv -- <opciones de r7 de run_grid.py>
    python nmf/holdout.py report --res nmf/out/holdout_r7/res_*.csv --out nmf/out/holdout_r7
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import peak as peakmod  # noqa: E402
import photcv  # noqa: E402
import run_grid as R  # noqa: E402
import wnmf  # noqa: E402

SNR_MAG = 5.0
PHASE_BINS = [-30.0, -5.0, 10.0, 40.0, 90.0]
PHASE_NAMES = ["subida", "máximo", "caída", "cola"]
C_AA = 2.99792458e18
PC_CM = 3.0856775814913673e18
FOUR_PI_D2 = 4.0 * np.pi * (10.0 * PC_CM) ** 2
V19_DIR = os.path.expanduser("~/SNDATA_ROOT/models/NON1ASED/NON1ASED.V19_CC+HostXT")
UV_BANDS = ("UVW2", "UVM2", "UVW1", "uvw2", "uvm2", "uvw1")


# ------------------------------------------------------------------------------- particiones
def split(objects, variant, n_folds=5, seed=0):
    """Particiones estratificadas por survey y por grupo de bandas (≥ 3: multi). Dentro de cada
    estrato el orden es aleatorio y el reparto sigue de un estrato al siguiente, para que las
    particiones queden del mismo tamaño (±1)."""
    col = f"in_{variant}"
    o = objects[objects[col].astype(str) == "True"].copy() if col in objects else objects.copy()
    o = o.drop_duplicates("sn").reset_index(drop=True)
    nb = o["bands"].fillna("").astype(str).str.split(";").map(len)
    o["stratum"] = o["survey"].astype(str) + "_" + np.where(nb >= 3, "multi", "pocas")
    rng = np.random.default_rng(seed)
    o["fold"] = -1
    start = 0
    for key in sorted(o["stratum"].unique()):
        idx = rng.permutation(np.flatnonzero(o["stratum"].to_numpy() == key))
        o.loc[idx, "fold"] = (start + np.arange(idx.size)) % n_folds
        start += idx.size
    return o[["sn", "survey", "stratum", "fold"]]


# ------------------------------------------------------------------------------- estiramiento
def fixed_stretch(objs, info, rise, lim=(0.5, 2.0)):
    """Estiramiento de objetos nuevos con los anchos de referencia de la corrida de entrenamiento
    (`summary.json["stretch"]`), sin recalcular la mediana con ellos (`run_grid.set_stretch` sí lo
    haría)."""
    for o in objs:
        if o.peaks["bol"][2]:
            continue
        for side, idx, attr in (("dec", 1, "stretch"), ("rise", 0, "stretch_rise")):
            if side == "rise" and not rise:
                continue
            ref = (info or {}).get(f"t_{side}_half_ref")
            w = o.peaks["bol_width"][idx]
            s = 1.0
            if ref and np.isfinite(ref) and np.isfinite(w) and w > 0:
                s = float(np.clip(w / ref, *lim))
            setattr(o, attr, s)


# ------------------------------------------------------------------------------- residuos
def test_residuals(Hf, lnw_grid, t_grid, pts, single=False, min_fit=3, min_test=3, fit=None):
    """Puntos de prueba con su modelo. Con `single`, cada componente se prueba sola (amplitud
    libre) y queda la de menor χ² en la mitad de ajuste: "la mejor SED" de una biblioteca.
    `fit`: máscara de la mitad de ajuste (por defecto `photcv.split_points`)."""
    A, ok = photcv.interp_components(Hf, lnw_grid, t_grid, pts["lnw"], pts["t"])
    if fit is None:
        fit = photcv.split_points(pts["t"], pts["band"])
    a, b = ok & fit, ok & ~fit
    k_need = 1 if single else Hf.shape[0]
    if a.sum() < max(min_fit, k_need) or b.sum() < min_test:
        return None
    w = 1.0 / pts["err"] ** 2
    extra = {}
    if single:
        best, best_chi, coef = None, np.inf, None
        for j in range(Hf.shape[0]):
            if not np.any(A[a, j] > 0):
                continue
            c = wnmf.transform(pts["y"][a][None, :], w[a][None, :], A[a][:, [j]].T)[0]
            chi = float(np.sum(w[a] * (pts["y"][a] - A[a][:, [j]] @ c) ** 2))
            if chi < best_chi:
                best, best_chi, coef = j, chi, c
        if best is None:
            return None
        model = A[b][:, [best]] @ coef
        extra = {"component": best}
    else:
        W = wnmf.transform(pts["y"][a][None, :], w[a][None, :], A[a].T)[0]
        model = A[b] @ W
    d = pd.DataFrame({"band": pts["band"][b], "t": pts["t"][b], "lam": np.exp(pts["lnw"][b]),
                      "y": pts["y"][b], "model": model, "err": pts["err"][b]})
    d["pull"] = (d["y"] - d["model"]) / d["err"]
    for key, v in extra.items():
        d[key] = v
    return d


def to_mag(d, snr=SNR_MAG):
    """Δm = −2.5 log10(modelo / dato) en puntos con S/N ≥ `snr` y modelo positivo."""
    keep = (d["y"] / d["err"] >= snr) & (d["model"] > 0)
    d = d[keep].copy()
    d["dmag"] = -2.5 * np.log10(d["model"] / d["y"])
    d["phase_bin"] = pd.cut(d["t"], PHASE_BINS, labels=PHASE_NAMES)
    return d


# ------------------------------------------------------------------------------- V19
def v19_basis(v19_dir, wave, t_grid, peak_range=(3300.0, 8800.0), types=("Ic-BL",)):
    """SED de V19 en la grilla (λ, τ) de la corrida, L_ν en 1e27 erg/s/Hz a 10 pc, con τ = 0 en el
    máximo pseudo-bolométrico (`peak_range`), igual que los objetos. NaN donde V19 no tiene datos
    (relleno 1e-12). Devuelve (Hf[n_sed, n_λ, n_t], nombres)."""
    import gzip
    with open(os.path.join(v19_dir, "NON1A.LIST")) as f:
        files = [ln.split()[3] for ln in f if ln.startswith("NON1A:") and ln.split()[2] in types]
    out, names = [], []
    for fn in files:
        path = os.path.join(v19_dir, fn)
        if not os.path.exists(path):
            path += ".gz"
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as f:
            d = np.loadtxt([ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")])
        ph = np.unique(d[:, 0])
        lv = d[d[:, 0] == ph[0], 1]
        fl = np.array([d[d[:, 0] == p, 2] for p in ph])
        fl = np.where(fl > 1e-8 * np.nanmax(fl), fl, np.nan)
        lnu = FOUR_PI_D2 * fl * lv[None, :] ** 2 / C_AA / R.L_UNIT          # (fase, λ)
        img = np.array([np.interp(wave, lv, r, left=np.nan, right=np.nan) for r in lnu]).T
        sel = (wave >= peak_range[0]) & (wave <= peak_range[1])
        c = (C_AA / wave) * np.abs(np.gradient(np.log(wave)))
        bol = np.nansum(c[sel, None] * img[sel], axis=0)
        bol[~np.isfinite(img[sel]).all(axis=0)] = np.nan
        tpk = float(ph[np.nanargmax(bol)])
        out.append(np.array([np.interp(t_grid + tpk, ph, row, left=np.nan, right=np.nan)
                             for row in img]))
        names.append(fn)
    return np.array(out), names


# ------------------------------------------------------------------------------- Khakpash+24
# Bandas de los datos -> bandas de los templates de Khakpash et al. (2024, ApJS 275, 37;
# github.com/fedhere/GPSNtempl, maketemplates/share_tmpls/all_templates.pkl).
KH_BANDS = {"ztfg": "g", "ptfg": "g", "g": "g", "g'": "g",
            "ztfr": "rp", "ptfr": "rp", "r": "rp", "r'": "rp",
            "ztfi": "ip", "ptfi": "ip", "i": "ip", "i'": "ip",
            "ptfB": "B", "B": "B", "V": "V", "R": "R", "I": "I", "uvotu": "U", "U": "U"}
KH_SHIFTS = np.arange(-10.0, 10.01, 0.5)


def load_khakpash(path, sntype="Ic-bl"):
    """{banda: (t, Δm)} con Δm = m − m_pico (≤ 0 = más débil, signo de Khakpash) de la mediana
    móvil. El pickle se abre con un Unpickler que solo acepta arreglos de numpy."""
    import pickle

    allowed = {("numpy", "ndarray"), ("numpy", "dtype"),
               ("numpy.core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "_reconstruct")}

    class _Safe(pickle.Unpickler):
        def find_class(self, module, name):
            if (module, name) not in allowed:
                raise pickle.UnpicklingError(f"global no permitido: {module}.{name}")
            if name == "_reconstruct":
                mod = getattr(np, "_core", None) or np.core
                return mod.multiarray._reconstruct
            return getattr(np, name)

    with open(path, "rb") as f:
        d = _Safe(f, encoding="latin1").load()
    out = {}
    for band, types in d.items():
        e = types.get(sntype) or {}
        if "t" not in e:
            continue
        t, m = np.asarray(e["t"], float), np.asarray(e["rollingMedian"], float)
        ok = np.isfinite(t) & np.isfinite(m)
        if ok.sum() >= 5:
            out[band] = (t[ok], m[ok])
    return out


def khakpash_residuals(tmpl, pts, shifts=KH_SHIFTS, min_fit=3, min_test=3, fit=None):
    """Mismo protocolo que `test_residuals`, con los templates por banda de Khakpash: en cada banda
    cubierta, amplitud (lineal en flujo) y desplazamiento t0 propios (sus templates están referidos
    al pico de cada banda), elegidos por χ² por punto en la mitad de ajuste. Fuera del rango del
    template el modelo es NaN (el punto no se evalúa)."""
    if fit is None:
        fit = photcv.split_points(pts["t"], pts["band"])
    w = 1.0 / pts["err"] ** 2
    model = np.full(pts["t"].size, np.nan)
    n_fit = n_test = 0
    for b in np.unique(pts["band"]):
        kb = KH_BANDS.get(str(b))
        if kb not in tmpl:
            continue
        tt, mm = tmpl[kb]
        inb = pts["band"] == b
        a = inb & fit
        best = None
        for s in shifts:
            f = 10.0 ** (0.4 * np.interp(pts["t"] - s, tt, mm, left=np.nan, right=np.nan))
            ok = a & np.isfinite(f)
            # al menos 2 puntos y la mitad de los de ajuste de la banda dentro del template
            if ok.sum() < max(2, int(np.ceil(0.5 * a.sum()))):
                continue
            amp = max(np.sum(w[ok] * pts["y"][ok] * f[ok]) / np.sum(w[ok] * f[ok] ** 2), 0.0)
            chi = np.sum(w[ok] * (pts["y"][ok] - amp * f[ok]) ** 2) / ok.sum()
            if best is None or chi < best[0]:
                best = (chi, amp, f, ok.sum())
        if best is None:
            continue
        _, amp, f, nf = best
        tb = inb & ~fit & np.isfinite(f)
        model[tb] = amp * f[tb]
        n_fit += nf
        n_test += tb.sum()
    if n_fit < min_fit or n_test < min_test:
        return None
    b = ~fit & np.isfinite(model)
    d = pd.DataFrame({"band": pts["band"][b], "t": pts["t"][b], "lam": np.exp(pts["lnw"][b]),
                      "y": pts["y"][b], "model": model[b], "err": pts["err"][b]})
    d["pull"] = (d["y"] - d["model"]) / d["err"]
    return d


# ------------------------------------------------------------------------------- comandos
def split_tb(t, band, y):
    """Mitad de ajuste: puntos alternados en el tiempo dentro de cada banda, con desempate por
    flujo. Da la misma partición en la tabla (mjd, flujo) y en los puntos alineados (τ, L): τ es
    monótona en mjd dentro de una banda y L es el flujo por una constante positiva."""
    t, band, y = np.asarray(t, float), np.asarray(band).astype(str), np.asarray(y, float)
    fit = np.zeros(t.size, bool)
    for b in np.unique(band):
        idx = np.flatnonzero(band == b)
        idx = idx[np.lexsort((y[idx], t[idx]))]
        fit[idx[::2]] = True
    return fit


def drop_test_rows(ph):
    """La tabla de fotometría sin la mitad de prueba (`split_tb`); espectros intactos."""
    keep = np.ones(len(ph), bool)
    phot = ((ph["origin"] == "phot").to_numpy() if "origin" in ph
            else np.ones(len(ph), bool))
    mjd, band, flux = ph["mjd"].to_numpy(), ph["band"].to_numpy(), ph["fnu_ujy"].to_numpy()
    for _, idx in ph.groupby("sn").indices.items():
        idx = idx[phot[idx]]
        fit = split_tb(mjd[idx], band[idx], flux[idx])
        keep[idx[~fit]] = False
    return ph[keep]


def _load_objects(ra, sns, leak_free=True):
    """Objetos retenidos. Con `leak_free`, el GP, el máximo y los anchos t±½ (de los que salen los
    estiramientos) vienen de un segundo ajuste con solo la mitad de ajuste de la fotometría; los
    puntos siguen siendo todos (la mitad de prueba se evalúa con esa alineación)."""
    cls, case = ra.classes[0], ra.cases[0]
    ph = R.load_class(cls, case, ra.exclude, use_forced=not ra.no_forced,
                      clean_atlas=ra.clean_atlas, cut_uv=ra.cut_uv, use_osc=ra.osc)
    ph = ph[ph["sn"].isin(set(sns))]
    dist, grid = R.load_distances(), R.make_grid(ra)
    objs, table = R.process_objects(ph, dist, grid, ra)
    if not leak_free:
        return objs, table
    fit_objs, _ = R.process_objects(drop_test_rows(ph), dist, grid, ra)
    peaks = {o.sn: o.peaks for o in fit_objs}
    kept = []
    for o in objs:
        if o.sn in peaks:
            o.peaks = peaks[o.sn]
            kept.append(o)
    return kept, table


# ------------------------------------------------------------------------------- libertad común
FREE_DT = np.arange(-6.0, 6.1, 2.0)
FREE_S = np.array([0.7, 0.85, 1.0, 1.2, 1.4])
FREE_EBV = np.array([0.0, 0.1, 0.2, 0.35, 0.5])


def ccm_alav(lam_aa, rv=3.1):
    """A_λ / A_V de Cardelli, Clayton & Mathis (1989), 0.3 ≤ x ≤ 8 μm⁻¹ (fuera: el borde)."""
    x = np.clip(1e4 / np.asarray(lam_aa, float), 0.3, 8.0)
    a, b = np.zeros_like(x), np.zeros_like(x)
    ir = x < 1.1
    a[ir], b[ir] = 0.574 * x[ir] ** 1.61, -0.527 * x[ir] ** 1.61
    op = (x >= 1.1) & (x < 3.3)
    y = x[op] - 1.82
    a[op] = (1 + 0.17699 * y - 0.50447 * y ** 2 - 0.02427 * y ** 3 + 0.72085 * y ** 4
             + 0.01979 * y ** 5 - 0.77530 * y ** 6 + 0.32999 * y ** 7)
    b[op] = (1.41338 * y + 2.28305 * y ** 2 + 1.07233 * y ** 3 - 5.38434 * y ** 4
             - 0.62251 * y ** 5 + 5.30260 * y ** 6 - 2.09002 * y ** 7)
    uv = x >= 3.3
    xu = x[uv]
    fa = np.where(xu >= 5.9, -0.04473 * (xu - 5.9) ** 2 - 0.009779 * (xu - 5.9) ** 3, 0.0)
    fb = np.where(xu >= 5.9, 0.2130 * (xu - 5.9) ** 2 + 0.1207 * (xu - 5.9) ** 3, 0.0)
    a[uv] = 1.752 - 0.316 * xu - 0.104 / ((xu - 4.67) ** 2 + 0.341) + fa
    b[uv] = -3.090 + 1.825 * xu + 1.206 / ((xu - 4.62) ** 2 + 0.263) + fb
    return a + b / rv


def free_residuals(Hf, lnw_grid, t_grid, pts, fit=None, dts=FREE_DT, ss=FREE_S, ebvs=FREE_EBV,
                   min_fit=3, min_test=3):
    """Como `test_residuals`, con la misma libertad para cualquier base: corrimiento en t,
    estiramientos de subida y bajada y enrojecimiento del host E(B−V) (CCM89, R_V = 3.1), elegidos
    por χ² por punto en la mitad de ajuste. τ' = (τ − dt)/s_r antes del máximo y /s_d después."""
    if fit is None:
        fit = photcv.split_points(pts["t"], pts["band"])
    w = 1.0 / pts["err"] ** 2
    y = pts["y"]
    red = 10.0 ** (-0.4 * 3.1 * ccm_alav(np.exp(pts["lnw"])))          # por unidad de E(B−V)
    best = None
    for dt in dts:
        tau = pts["t"] - dt
        for sr in ss:
            for sd in ss:
                tt = np.where(tau < 0, tau / sr, tau / sd)
                A, ok = photcv.interp_components(Hf, lnw_grid, t_grid, pts["lnw"], tt)
                a, b = ok & fit, ok & ~fit
                if a.sum() < max(min_fit, Hf.shape[0]) or b.sum() < min_test:
                    continue
                for e in ebvs:
                    Ad = A * (red ** e)[:, None]
                    W = wnmf.transform(y[a][None, :], w[a][None, :], Ad[a].T)[0]
                    chi = float(np.sum(w[a] * (y[a] - Ad[a] @ W) ** 2)) / a.sum()
                    if best is None or chi < best[0]:
                        best = (chi, Ad[b] @ W, b, (dt, sr, sd, e))
    if best is None:
        return None
    _, model, b, par = best
    d = pd.DataFrame({"band": pts["band"][b], "t": pts["t"][b], "lam": np.exp(pts["lnw"][b]),
                      "y": y[b], "model": model, "err": pts["err"][b]})
    d["pull"] = (d["y"] - d["model"]) / d["err"]
    d["free_dt"], d["free_sr"], d["free_sd"], d["free_ebv"] = par
    return d


def cmd_eval(a, rest):
    ra = R.build_parser().parse_args(rest)
    t_grid, wave = R.make_grid(ra)
    lnw_grid = np.log(wave)
    with open(os.path.join(a.run, "summary.json"), encoding="utf-8") as f:
        summ = json.load(f)
    m = np.load(os.path.join(a.run, "nmf.npz"))
    if not (np.allclose(m["t_grid"], t_grid) and np.allclose(m["wave"], wave)):
        sys.exit("la grilla de las opciones no coincide con la de la corrida")
    folds = pd.read_csv(a.folds, dtype={"sn": str})
    part = folds if a.fold < 0 else folds[folds["fold"] == a.fold]
    leak_free = not a.leaky
    objs, table = _load_objects(ra, part["sn"], leak_free=leak_free)
    variant = summ["variant"]
    stretch = variant in peakmod.STRETCH_VARIANTS
    if stretch:
        fixed_stretch(objs, summ.get("stretch"), variant == "bolstretch2", ra.stretch_lim)
    Hn = photcv.full_components(m["H"], m["good"], wave.size, t_grid.size)
    models = [(a.label, Hn, False, True)]
    if a.nmf_best:       # biblioteca de plantillas fijas de la corrida: W_i H de cada objeto
        models += [(f"{a.label}_mejor",
                    photcv.full_components(m["W"] @ m["H"], m["good"], wave.size, t_grid.size),
                    True, True)]
    if a.free:
        models += [(f"{a.label}_libre", Hn, "free", True)]
    if a.v19:
        Hv, _ = v19_basis(a.v19_dir, wave, t_grid, tuple(ra.peak_range or (3300.0, 8800.0)))
        models += [("v19_base6", Hv, False, False), ("v19_mejor", Hv, True, False)]
        if a.free:
            models += [("v19_libre", Hv, "free", False)]
    if a.khakpash:
        models += [("khakpash", load_khakpash(a.khakpash), "kh", False)]
    if a.models:
        models = [m for m in models if m[0] in a.models]
    survey = table.set_index("sn")["survey"].to_dict()
    fold_of = part.set_index("sn")["fold"].to_dict()
    rows = []
    for o in objs:
        for name, Hf, single, use_stretch in models:
            saved = (getattr(o, "stretch", 1.0), getattr(o, "stretch_rise", 1.0))
            if stretch and not use_stretch:   # V19 en tiempo físico desde el máximo, sin estirar
                o.stretch = o.stretch_rise = 1.0
            r = R.aligned(o, variant, (t_grid, wave), ra)
            o.stretch, o.stretch_rise = saved
            if r is None or r[2] is None:
                continue
            p = r[2]
            fit = split_tb(p["t"], p["band"], p["y"]) if leak_free else None
            if single == "kh":
                d = khakpash_residuals(Hf, p, fit=fit)
            elif single == "free":
                d = free_residuals(Hf, lnw_grid, t_grid, p, fit=fit)
            else:
                d = test_residuals(Hf, lnw_grid, t_grid, p, single=single, fit=fit)
            if d is None:
                continue
            rows.append(d.assign(sn=o.sn, survey=survey.get(o.sn, ""), fold=fold_of.get(o.sn),
                                 model_name=name))
    res = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    res.to_csv(a.out, index=False, float_format="%.6g")
    n = res.groupby("model_name")["sn"].nunique().to_dict() if len(res) else {}
    print(f"{len(objs)} objetos retenidos procesados; evaluados por modelo: {n} -> {a.out}")
    return 0


def band_group(b):
    b = str(b)
    if b in UV_BANDS or b.lower().startswith("uv"):
        return "UV"
    return {"ztfg": "g", "ztfr": "r", "atlasc": "c", "atlaso": "o"}.get(b, "otras")


def _stats(x):
    return pd.Series({"n_pts": len(x), "n_sn": x["sn"].nunique(),
                      "med_abs": np.median(np.abs(x["dmag"])),
                      "p16": np.percentile(x["dmag"], 16), "p50": np.median(x["dmag"]),
                      "p84": np.percentile(x["dmag"], 84)})


def summarize(res, snr=SNR_MAG):
    d = to_mag(res, snr)
    d["bgroup"] = d["band"].map(band_group)
    by_band = d.groupby(["model_name", "bgroup"]).apply(_stats, include_groups=False)
    by_phase = d.groupby(["model_name", "phase_bin"], observed=True).apply(_stats,
                                                                          include_groups=False)
    per_obj = d.groupby(["model_name", "sn"])["dmag"].apply(lambda x: np.median(np.abs(x)))
    tot = per_obj.groupby("model_name").describe(percentiles=[0.16, 0.5, 0.84])
    return d, by_band, by_phase, per_obj, tot


def cmd_report(a):
    files = sorted({f for p in a.res for f in glob.glob(p)})
    res = pd.concat([pd.read_csv(f, dtype={"sn": str}) for f in files], ignore_index=True)
    if a.common:
        # Solo objetos evaluados por todos los modelos: la comparación es pareada.
        n_models = res["model_name"].nunique()
        ok = res.groupby("sn")["model_name"].nunique()
        res = res[res["sn"].isin(ok[ok == n_models].index)]
    d, by_band, by_phase, per_obj, tot = summarize(res, a.snr)
    os.makedirs(a.out, exist_ok=True)
    d.to_csv(os.path.join(a.out, "holdout_points.csv"), index=False, float_format="%.5g")
    per_obj.rename("med_abs_dmag").reset_index().to_csv(
        os.path.join(a.out, "holdout_per_object.csv"), index=False, float_format="%.4g")
    with open(os.path.join(a.out, "holdout.md"), "w", encoding="utf-8") as f:
        f.write(f"# SN retenidas ({len(files)} archivos; pareado: {a.common})\n\n")
        f.write("## |Δm| mediano por objeto\n\n" + tot.round(3).to_string() + "\n\n")
        f.write("## Por grupo de banda\n\n" + by_band.round(3).to_string() + "\n\n")
        f.write("## Por fase\n\n" + by_phase.round(3).to_string() + "\n")
    print(tot.round(3).to_string())
    print(by_band.round(3).to_string())
    print(by_phase.round(3).to_string())
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.5, 4))
        bins = np.arange(-30, 91, 10)
        for name, g in d.groupby("model_name"):
            mids, med, lo, hi = [], [], [], []
            for b0, b1 in zip(bins[:-1], bins[1:]):
                x = np.abs(g["dmag"][(g["t"] >= b0) & (g["t"] < b1)])
                if len(x) >= 10:
                    mids.append(0.5 * (b0 + b1))
                    med.append(np.median(x))
                    lo.append(np.percentile(x, 16))
                    hi.append(np.percentile(x, 84))
            ax.errorbar(mids, med, yerr=[np.subtract(med, lo), np.subtract(hi, med)],
                        marker="o", capsize=2, label=name)
        ax.set_xlabel("τ desde el máximo pseudo-bolométrico [d]")
        ax.set_ylabel("|Δm| en la mitad de prueba [mag]")
        ax.legend()
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, "holdout_phase.png"), dpi=150)
    return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    rest = []
    if "--" in argv:
        i = argv.index("--")
        argv, rest = argv[:i], argv[i + 1:]
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("split")
    s.add_argument("--objects", required=True)
    s.add_argument("--variant", default="bolstretch2")
    s.add_argument("--n-folds", type=int, default=5)
    s.add_argument("--seed", type=int, default=0)
    s.add_argument("--out", required=True)
    e = sub.add_parser("eval")
    e.add_argument("--run", required=True, help="<out>/<clase>/<variante>_<caso> de run_grid")
    e.add_argument("--folds", required=True)
    e.add_argument("--fold", type=int, default=-1, help="-1: todos los objetos de folds.csv")
    e.add_argument("--label", default="nmf_holdout")
    e.add_argument("--v19", action="store_true")
    e.add_argument("--v19-dir", default=V19_DIR)
    e.add_argument("--khakpash", default=None, help="all_templates.pkl de GPSNtempl (Ic-bl)")
    e.add_argument("--leaky", action="store_true",
                   help="protocolo anterior: GP, máximo y estiramientos con toda la fotometría")
    e.add_argument("--free", action="store_true",
                   help="agrega <label>_libre y v19_libre (t0, s_r, s_d y E(B−V) del host libres)")
    e.add_argument("--nmf-best", action="store_true",
                   help="agrega <label>_mejor: la mejor plantilla única W_i H de la corrida")
    e.add_argument("--models", nargs="+", default=None,
                   help="evaluar solo estos modelos (p. ej. khakpash), para no repetir los demás")
    e.add_argument("--out", required=True)
    r = sub.add_parser("report")
    r.add_argument("--res", nargs="+", required=True)
    r.add_argument("--snr", type=float, default=SNR_MAG)
    r.add_argument("--common", action="store_true", help="solo objetos evaluados por todos")
    r.add_argument("--plot", action="store_true")
    r.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "split":
        f = split(pd.read_csv(a.objects, dtype={"sn": str}), a.variant, a.n_folds, a.seed)
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        f.to_csv(a.out, index=False)
        print(f.groupby("fold").size().to_string())
        print(pd.crosstab(f["stratum"], f["fold"]).to_string())
        return 0
    if a.cmd == "eval":
        return cmd_eval(a, rest)
    return cmd_report(a)


if __name__ == "__main__":
    sys.exit(main())
