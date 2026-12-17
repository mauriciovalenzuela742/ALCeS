"""Prueba cerrada contra ZTF BTS: simulación semianalítica de una muestra limitada en magnitud (A2,
2026-12-06).

Qué hace:
1. Para cada SED de una biblioteca NON1ASED (NMF o V19), magnitudes AB sintéticas en ZTF g y r
   (curvas de transmisión reales) en una grilla de z: pico en r, pico en g y g − r en el pico de r.
2. Monte Carlo como SNANA: SED según WGT del SIMGEN_INCLUDE (o 1/V_max), z según volumen comóvil ×
   tasa (1+z)^α / (1+z), MAGOFF + Gauss(MAGSMEAR) de cada SED y extinción de la Vía Láctea sorteada
   de la muestra observada.
3. Corte de BTS: pico ≤ 18.5 mag en g o r (Fremling+20, Perley+20).
4. Compara z, M_r en el pico (sin corrección K en ninguno de los dos lados: magnitud en la banda
   observada menos μ) y g − r en el pico con las Ic-BL de BTS observadas (pico = detección más
   brillante de las alertas, como en BTS). Pruebas KS y Anderson–Darling.
También guarda la distribución volumétrica de M_r (la función de luminosidad, A3).

Uso (en Leftraru, por SLURM):
    python nmf/bts_sim.py --lib NMF_r6x <dir SED> <SIMGEN_INCLUDE> wgt \
        --lib V19 <dir V19> <SIMGEN_INCLUDE V19> wgt --out paper/icbl_nmf/results/bts
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import export_snana as E  # noqa: E402
import synphot_filters as SP  # noqa: E402

ROOT = os.path.join(HERE, "..")
FILTER_DIR = os.path.expanduser("~/SNDATA_ROOT/filters/ZTF")
SAMPLE = os.path.join(ROOT, "assemble", "out", "ztf_icbl", "sample.csv")
PHOT = os.path.join(ROOT, "assemble", "out", "ztf_icbl", "photometry.csv")
BTS = os.path.join(ROOT, "catalog", "objects", "parts", "ztf_bts.csv")
MLIM_BTS = 18.5
ZGRID = np.linspace(0.003, 0.5, 160)


def class_inputs(cls=None):
    """Muestra, fotometría y subclases de BTS de una clase de classes.yaml (nmf-clases). Sin clase,
    las rutas de Ic-BL de siempre (regresión exacta con r8)."""
    if cls is None:
        return {"sample": SAMPLE, "phot": PHOT, "subclasses": ["Ic-BL"], "label": "Ic-BL"}
    import classes
    c = classes.get(cls)
    d = os.path.join(ROOT, "assemble", "out", c["ztf_sample"])
    return {"sample": os.path.normpath(os.path.join(d, "sample.csv")),
            "phot": os.path.normpath(os.path.join(d, "photometry.csv")),
            "subclasses": list(c["bts_subclasses"]), "label": c["label"]}


# ------------------------------------------------------------------------------- biblioteca
def read_list(sed_dir):
    """{INDEX: archivo} de NON1A.LIST."""
    out = {}
    with open(os.path.join(sed_dir, "NON1A.LIST")) as f:
        for ln in f:
            p = ln.split()
            if len(p) >= 4 and p[0] == "NON1A:":
                out[int(p[1])] = p[3]
    return out


def read_include(path):
    """Filas NON1A: INDEX WGT MAGOFF MAGSMEAR SNTYPE [## tipo nombre]."""
    rows = []
    with open(path) as f:
        for ln in f:
            if not ln.lstrip().startswith("NON1A:"):
                continue
            body, _, com = ln.partition("##")
            p = body.split()
            rows.append({"index": int(p[1]), "wgt": float(p[2]), "magoff": float(p[3]),
                         "magsmear": float(p[4]), "name": com.split()[-1] if com.strip() else ""})
    return pd.DataFrame(rows)


def sed_path(sed_dir, fn):
    p = os.path.join(sed_dir, fn)
    return p if os.path.exists(p) else p + ".gz"


def sampled_peak(phases, mag, step, n_off=8):
    """Pico visto con un muestreo regular de paso `step` (días en reposo), promediado sobre la fase
    inicial: la detección más brillante de un survey con esa cadencia, no el máximo verdadero."""
    ok = np.isfinite(mag)
    if ok.sum() < 2:
        return np.nan
    ph, m = phases[ok], mag[ok]
    peaks = []
    for off in np.arange(n_off) * step / n_off:
        s = np.arange(ph[0] + off, ph[-1], step)
        if s.size:
            peaks.append(np.interp(s, ph, m).min())
    return float(np.mean(peaks)) if peaks else np.nan


def peak_table(phases, lam, flux, filters, zgrid=ZGRID, cadence=0.0):
    """(m_r pico, m_g pico, g − r en el pico de r) sin el término de distancia, por z. Con
    `cadence` > 0 (días en el marco observado) los picos son los de un muestreo con esa cadencia."""
    out = np.full((3, zgrid.size), np.nan)
    for i, z in enumerate(zgrid):
        mr = SP.ab_mags(lam, flux, *filters["r"], z=z)
        mg = SP.ab_mags(lam, flux, *filters["g"], z=z)
        if not np.isfinite(mr).any():
            continue
        j = int(np.nanargmin(mr))
        pr, pg = mr[j], np.nanmin(mg) if np.isfinite(mg).any() else np.nan
        if cadence > 0:
            step = cadence / (1.0 + z)
            pr, pg = sampled_peak(phases, mr, step), sampled_peak(phases, mg, step)
        out[:, i] = pr, pg, mg[j] - mr[j]
    return out


def load_library(sed_dir, include, filters, zgrid=ZGRID, cadence=0.0):
    lib = read_include(include)
    files = read_list(sed_dir)
    params = os.path.join(sed_dir, "params.csv")
    if os.path.exists(params):
        pr = pd.read_csv(params, dtype={"sn": str}).set_index("index")
        lib["name"] = [pr["sn"].get(i, n) for i, n in zip(lib["index"], lib["name"])]
        lib["M6400_peak"] = [pr["M6400_peak"].get(i, np.nan) for i in lib["index"]]
    tabs = []
    for idx in lib["index"]:
        ph, lam, fl = E.read_sed(sed_path(sed_dir, files[idx]))
        tabs.append(peak_table(ph, lam, fl, filters, zgrid, cadence))
    return lib, np.array(tabs)                       # (n_sed, 3, n_z)


# ------------------------------------------------------------------------------- Monte Carlo
def draw_z(n, rng, zmin=ZGRID[0], zmax=ZGRID[-1], alpha=2.7):
    """z con densidad ∝ dV_c/dz · (1+z)^α / (1+z) (tasa volumétrica; dilatación del tiempo)."""
    zt, dc, _ = E._comoving_table()
    zf = np.linspace(zmin, zmax, 4000)
    d = np.interp(zf, zt, dc)
    ez = np.sqrt(E.OM * (1 + zf) ** 3 + 1 - E.OM)
    pdf = d ** 2 / ez * (1 + zf) ** (alpha - 1)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(zf))])
    return np.interp(rng.random(n) * cdf[-1], cdf, zf)


def simulate(lib, tabs, weights, n, rng, mw=None, zgrid=ZGRID, mlim=MLIM_BTS, alpha=2.7,
             clip=3.0):
    """Eventos generados (todos) con la marca `sel` del corte de BTS. MAGSMEAR es una dispersión
    gaussiana coherente recortada a ±`clip` σ, como SIGMACLIP_MAGSMEAR de SNANA (snlc_sim.c)."""
    w = np.asarray(weights, float)
    j = rng.choice(len(lib), size=n, p=w / w.sum())
    z = draw_z(n, rng, zgrid[0], zgrid[-1], alpha)
    zt, _, mut = E._comoving_table()
    mu = np.interp(z, zt[1:], mut[1:])
    k = np.clip(np.searchsorted(zgrid, z) - 1, 0, zgrid.size - 2)
    f = (z - zgrid[k]) / (zgrid[k + 1] - zgrid[k])
    v = tabs[j, :, k] * (1 - f[:, None]) + tabs[j, :, k + 1] * f[:, None]   # (n, 3)
    g = rng.normal(0.0, 1.0, n)
    if clip:
        bad = np.abs(g) > clip
        while bad.any():                                    # redibuja fuera de ±clip (truncada)
            g[bad] = rng.normal(0.0, 1.0, bad.sum())
            bad = np.abs(g) > clip
    dm = lib["magoff"].to_numpy()[j] + g * lib["magsmear"].to_numpy()[j]
    a_g = a_r = np.zeros(n)
    if mw is not None and len(mw):
        pick = rng.integers(0, len(mw), n)
        a_g, a_r = mw[pick, 0], mw[pick, 1]
    Mr = v[:, 0] + dm
    m_r, m_g = Mr + mu + a_r, v[:, 1] + dm + mu + a_g
    sel = np.isfinite(m_r) & (np.fmin(m_r, np.where(np.isfinite(m_g), m_g, np.inf)) <= mlim)
    return pd.DataFrame({"sed": lib["name"].to_numpy()[j], "z": z, "M_r": Mr, "g_r": v[:, 2],
                         "m_r": m_r, "m_g": m_g, "sel": sel})


def library_weights(lib, mode, objects=None, bts_names=()):
    """'wgt' (SIMGEN_INCLUDE) o 'vmax' (1/V_max por survey con M6400_peak); sufijo '-nobts'
    quita las SED de SN de BTS (control de circularidad)."""
    base, _, drop = mode.partition("-")
    if base == "wgt":
        w = lib["wgt"].to_numpy(float).copy()
    elif base == "unif":
        w = np.ones(len(lib))
    elif base == "vmax":
        surv = objects.set_index("sn")["survey"].reindex(lib["name"]).fillna("otro").to_numpy()

        class _Lim(dict):
            def get(self, key, default=None):
                return super().get(key, 18.0)
        w, _ = E.vmax_weights(lib["M6400_peak"].to_numpy(float), surv,
                              _Lim(E.parse_mlim(E.MLIM_DEFAULT)))
    else:
        raise ValueError(f"pesos desconocidos: {mode}")
    if drop == "nobts":
        w = np.where(lib["name"].isin(set(bts_names)), 0.0, w)
    return w


# ------------------------------------------------------------------------------- observado
def observed(sample, phot, bts_names, mlim=MLIM_BTS, dt_gr=3.0):
    """Ic-BL de BTS con pico ≤ mlim en g o r: z, M_r (pico en r corregido por la Vía Láctea, menos
    μ), g − r en el pico de r (g interpolado si hay puntos a ambos lados a ≤ dt_gr días)."""
    zt, _, mut = E._comoving_table()
    s = sample[sample["sn"].isin(set(bts_names))].set_index("sn")
    rows = []
    for sn, p in phot[phot["sn"].isin(s.index)].groupby("sn"):
        r, g = p[p["band"] == "ztfr"].sort_values("mjd"), p[p["band"] == "ztfg"].sort_values("mjd")
        if r.empty:
            continue
        m_r, m_g = r["mag_ab"].min(), g["mag_ab"].min() if len(g) else np.nan
        if not (min(m_r, m_g if np.isfinite(m_g) else np.inf) <= mlim):
            continue
        z = float(s.loc[sn, "z_helio"])
        i = r["mag_ab_mwcorr"].idxmin()
        t, Mr = r.loc[i, "mjd"], r.loc[i, "mag_ab_mwcorr"] - np.interp(z, zt[1:], mut[1:])
        gr = np.nan
        if len(g):
            before, after = g[g["mjd"] <= t], g[g["mjd"] >= t]
            if len(before) and len(after) and t - before["mjd"].iloc[-1] <= dt_gr \
                    and after["mjd"].iloc[0] - t <= dt_gr:
                gr = np.interp(t, g["mjd"], g["mag_ab_mwcorr"]) - r.loc[i, "mag_ab_mwcorr"]
        a = p.groupby("band")["a_mw"].median()
        rows.append({"sn": sn, "z": z, "M_r": Mr, "g_r": gr, "m_r": m_r, "m_g": m_g,
                     "a_g": a.get("ztfg", np.nan), "a_r": a.get("ztfr", np.nan)})
    return pd.DataFrame(rows)


def compare(sim, obs, var):
    a, b = obs[var].dropna().to_numpy(), sim[var].dropna().to_numpy()
    if len(a) < 3 or len(b) < 3:
        return {}
    ad = stats.anderson_ksamp([a, b], method=stats.PermutationMethod(n_resamples=999)
                              if len(b) < 2000 else None)
    return {"var": var, "n_obs": len(a), "med_obs": np.median(a), "med_sim": np.median(b),
            "p16_obs": np.percentile(a, 16), "p84_obs": np.percentile(a, 84),
            "p16_sim": np.percentile(b, 16), "p84_sim": np.percentile(b, 84),
            "KS_p": stats.ks_2samp(a, b).pvalue, "AD_p": float(ad.pvalue)}


# ------------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", nargs=4, action="append", required=True,
                    metavar=("LABEL", "SED_DIR", "INCLUDE", "PESOS"),
                    help="PESOS: wgt | vmax | wgt-nobts | vmax-nobts")
    ap.add_argument("--objects", default=None, help="objects.csv con sn,survey (para vmax)")
    ap.add_argument("--n", type=int, default=2000000)
    ap.add_argument("--alpha", type=float, default=2.7)
    ap.add_argument("--mlim", type=float, default=MLIM_BTS)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--cadence", type=float, default=0.0,
                    help="días (observador) entre visitas por banda; 0 = pico verdadero")
    ap.add_argument("--clip", type=float, default=3.0, help="recorte de MAGSMEAR en σ (SNANA: 3)")
    ap.add_argument("--class", dest="cls", default=None,
                    help="clase de classes.yaml (muestra y subclases de BTS); sin ella, Ic-BL")
    ap.add_argument("--filters-dir", default=FILTER_DIR)
    ap.add_argument("--filter-fmt", default="ztf-{b}.txt", help="nombre de archivo de la banda {b}")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    ci = class_inputs(a.cls)
    filters = {b: SP.read_filter(os.path.join(a.filters_dir, a.filter_fmt.format(b=b)))
               for b in "gr"}
    bts = pd.read_csv(BTS, dtype=str)
    bts_names = set(bts.loc[bts["subclass"].isin(ci["subclasses"]), "sn_name"])
    obs = observed(pd.read_csv(ci["sample"], dtype={"sn": str}),
                   pd.read_csv(ci["phot"], dtype={"sn": str}), bts_names, a.mlim)
    obs.to_csv(os.path.join(a.out, "obs.csv"), index=False, float_format="%.5g")
    mw = obs[["a_g", "a_r"]].dropna().to_numpy()
    objects = pd.read_csv(a.objects, dtype={"sn": str}) if a.objects else None
    cache, rows, lf = {}, [], []
    for label, sed_dir, include, mode in a.lib:
        key = (sed_dir, include)
        if key not in cache:
            cache[key] = load_library(sed_dir, include, filters, cadence=a.cadence)
        lib, tabs = cache[key]
        w = library_weights(lib, mode, objects, bts_names)
        sim = simulate(lib, tabs, w, a.n, np.random.default_rng(a.seed), mw, mlim=a.mlim,
                       alpha=a.alpha, clip=a.clip)
        s = sim[sim["sel"]]
        s.sample(min(len(s), 20000), random_state=0).to_csv(
            os.path.join(a.out, f"sim_{label}.csv"), index=False, float_format="%.5g")
        for var in ("z", "M_r", "g_r"):
            c = compare(s, obs, var)
            if c:
                rows.append({"modelo": label, "pesos": mode, "n_sed": int((w > 0).sum()), **c})
        q = np.percentile(sim["M_r"].dropna(), [5, 16, 50, 84, 95])
        lf.append({"modelo": label, "pesos": mode, **{f"M_r_p{p}": v for p, v in
                                                      zip((5, 16, 50, 84, 95), q)},
                   "frac_sel": float(sim["sel"].mean())})
        print(f"{label} ({mode}): {len(s)} seleccionadas de {a.n}", flush=True)
    res, lfd = pd.DataFrame(rows), pd.DataFrame(lf)
    res.to_csv(os.path.join(a.out, "bts_compare.csv"), index=False, float_format="%.4g")
    lfd.to_csv(os.path.join(a.out, "lf_volumetric.csv"), index=False, float_format="%.4g")
    with open(os.path.join(a.out, "bts_compare.md"), "w", encoding="utf-8") as f:
        f.write(f"# Prueba cerrada contra ZTF BTS (pico ≤ {a.mlim} en g o r)\n\n"
                f"Observadas: {len(obs)} {ci['label']} de BTS; g − r medible en "
                f"{obs['g_r'].notna().sum()}.\n\n")
        f.write(res.to_string(index=False, float_format=lambda x: f"{x:.3g}") + "\n\n")
        f.write("## Función de luminosidad volumétrica (M_r en el pico, banda observada)\n\n")
        f.write(lfd.to_string(index=False, float_format=lambda x: f"{x:.3g}") + "\n")
    print(open(os.path.join(a.out, "bts_compare.md"), encoding="utf-8").read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
