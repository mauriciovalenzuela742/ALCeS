"""Colores griz de DES predichos por una biblioteca NON1ASED, comparados con supernovas observadas
(tarea T2 del plan frolicking-ember, 2026-12-17).

Para cada objeto observado a redshift z:
1. `template_mags`: magnitud AB sintética (sin término de distancia) de cada SED en cada banda, en
   las fases observadas convertidas a reposo (fase_obs / (1+z)). NaN si la banda desplazada cae
   fuera de la SED o la fase fuera del rango del template: no se extrapola.
2. `observed_colors`: colores observados con épocas de dos bandas separadas a lo más `dt` días.
3. `residuals`: mediana y percentiles 16/84 del color predicho, ponderados por el peso de cada SED
   (p. ej. 1/V_max), y pull = (obs − mediana) / hypot((p84 − p16)/2, err).

Las fases observadas son relativas al pico observado en r del objeto; las de los templates, al pico
del template (convención de export_snana).

Uso:
    python nmf/des_colors.py --lib NMF_r8u <dir SED> <SIMGEN_INCLUDE> vmax --objects <objects.csv> \
        --obs assemble/out/des/ --filters-dir filters/decam --out paper/icbl_nmf/results/des
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bts_sim as B  # noqa: E402
import export_snana as E  # noqa: E402
import synphot_filters as SP  # noqa: E402

PAIRS = [("desg", "desr"), ("desr", "desi"), ("desi", "desz")]
LAM_EFF = {"desg": 4800.0, "desr": 6400.0, "desi": 7800.0, "desz": 9200.0}


def load_filters(filters_dir, bands=("g", "r", "i", "z")):
    """{'desg': (λ, T), ...} desde DECam_<b>.dat."""
    return {f"des{b}": SP.read_filter(os.path.join(filters_dir, f"DECam_{b}.dat")) for b in bands}


def _sed_mags(sed_file, filters, z):
    """(fases en reposo, {banda: m[n_fase]}) de una SED a redshift z."""
    ph, lam, fl = E.read_sed(sed_file)
    return ph, {b: SP.ab_mags(lam, fl, lf, tf, z=z) for b, (lf, tf) in filters.items()}


def template_mags(sed_dir, include, filters, z, phases_obs, weights=None):
    """DataFrame[sed, w, phase_obs, band, m] de todas las SED de la biblioteca."""
    lib = B.read_include(include)
    files = B.read_list(sed_dir)
    w = np.ones(len(lib)) if weights is None else np.asarray(weights, float)
    pr = np.asarray(phases_obs, float) / (1.0 + z)
    rows = []
    for k, idx in enumerate(lib["index"]):
        ph, mags = _sed_mags(B.sed_path(sed_dir, files[idx]), filters, z)
        name = lib["name"].iloc[k] or str(idx)
        for b, m in mags.items():
            ok = np.isfinite(m)
            if ok.sum() >= 2:
                v = np.interp(pr, ph[ok], m[ok], left=np.nan, right=np.nan)
            else:
                v = np.full(pr.size, np.nan)
            for po, vv in zip(phases_obs, v):
                rows.append({"sed": name, "w": w[k], "phase_obs": float(po), "band": b, "m": vv})
    return pd.DataFrame(rows)


def observed_colors(phot, pairs=PAIRS, dt=1.5):
    """DataFrame[name, phase_obs, pair, obs, err] con la época de la primera banda y la más cercana
    de la segunda a ≤ dt días; el color usa magnitudes ya corregidas por la Vía Láctea."""
    rows = []
    for name, p in phot.groupby("name"):
        for b1, b2 in pairs:
            p1, p2 = p[p["band"] == b1], p[p["band"] == b2]
            if p1.empty or p2.empty:
                continue
            t2 = p2["phase_obs"].to_numpy()
            for _, r in p1.iterrows():
                j = int(np.argmin(np.abs(t2 - r["phase_obs"])))
                if abs(t2[j] - r["phase_obs"]) > dt:
                    continue
                q = p2.iloc[j]
                rows.append({"name": name, "phase_obs": float(r["phase_obs"]),
                             "pair": f"{b1}-{b2}", "obs": r["mag"] - q["mag"],
                             "err": float(np.hypot(r["err"], q["err"]))})
    return pd.DataFrame(rows, columns=["name", "phase_obs", "pair", "obs", "err"])


def weighted_quantiles(x, w, qs):
    """Cuantiles de x con pesos w (CDF escalonada; ignora NaN y peso cero)."""
    x, w = np.asarray(x, float), np.asarray(w, float)
    ok = np.isfinite(x) & (w > 0)
    if not ok.any():
        return [np.nan] * len(qs)
    o = np.argsort(x[ok])
    xs, cw = x[ok][o], np.cumsum(w[ok][o])
    cw /= cw[-1]
    return [float(xs[min(np.searchsorted(cw, q), xs.size - 1)]) for q in qs]


def pull(obs, err, med, p16, p84):
    return (obs - med) / np.hypot(0.5 * (p84 - p16), err)


def residuals(obs_colors, sample, sed_dir, include, filters, weights):
    """Une colores observados y predichos: DataFrame[name, z, phase_obs, pair, lam_rest_1,
    lam_rest_2, obs, err, pred_med, pred_p16, pred_p84, pull]."""
    rows = []
    zs = sample.set_index("name")["z"]
    for name, c in obs_colors.groupby("name"):
        z = float(zs[name])
        t = template_mags(sed_dir, include, filters, z, sorted(c["phase_obs"].unique()), weights)
        tm = t.pivot_table(index=["sed", "w", "phase_obs"], columns="band", values="m",
                           dropna=False).reset_index()
        for _, r in c.iterrows():
            b1, b2 = r["pair"].split("-")
            s = tm[np.isclose(tm["phase_obs"], r["phase_obs"])]
            col = s[b1] - s[b2] if b1 in s and b2 in s else pd.Series(dtype=float)
            med, p16, p84 = weighted_quantiles(col, s["w"], [0.5, 0.16, 0.84])
            rows.append({"name": name, "z": z, "phase_obs": r["phase_obs"], "pair": r["pair"],
                         "lam_rest_1": LAM_EFF.get(b1, np.nan) / (1 + z),
                         "lam_rest_2": LAM_EFF.get(b2, np.nan) / (1 + z),
                         "obs": r["obs"], "err": r["err"], "pred_med": med, "pred_p16": p16,
                         "pred_p84": p84, "pull": pull(r["obs"], r["err"], med, p16, p84)})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", nargs=4, action="append", required=True,
                    metavar=("LABEL", "SED_DIR", "INCLUDE", "PESOS"))
    ap.add_argument("--objects", help="objects.csv de la biblioteca (para pesos vmax)")
    ap.add_argument("--obs", required=True, help="dir con sample.csv y photometry.csv de DES")
    ap.add_argument("--filters-dir", default=os.path.join(HERE, "..", "filters", "decam"))
    ap.add_argument("--phase-max", type=float, default=40.0, help="|fase obs| máxima [d]")
    ap.add_argument("--dt", type=float, default=1.5)
    ap.add_argument("--types", nargs="+", help="tipos espectroscópicos a usar (p. ej. SNIc SNIbc)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    filters = load_filters(a.filters_dir)
    sample = pd.read_csv(os.path.join(a.obs, "sample.csv")).rename(
        columns={"sn": "name", "z_helio": "z"})
    if a.types:
        sample = sample[sample["type_spec"].isin(a.types)]
    phot = pd.read_csv(os.path.join(a.obs, "photometry.csv")).rename(
        columns={"sn": "name", "mag_ab_mwcorr": "mag", "mag_err": "err"})
    phot = phot[(~phot["is_limit"].astype(bool)) & phot["name"].isin(sample["name"])
                & (phot["phase_obs"].abs() <= a.phase_max)]
    oc = observed_colors(phot, dt=a.dt)
    objects = pd.read_csv(a.objects) if a.objects else None
    summ = []
    for label, sed_dir, inc, mode in a.lib:
        lib = B.read_include(inc)
        if os.path.exists(os.path.join(sed_dir, "params.csv")):
            pr = pd.read_csv(os.path.join(sed_dir, "params.csv"), dtype={"sn": str}).set_index("index")
            lib["name"] = [pr["sn"].get(i, n) for i, n in zip(lib["index"], lib["name"])]
            lib["M6400_peak"] = [pr["M6400_peak"].get(i, np.nan) for i in lib["index"]]
        w = B.library_weights(lib, mode, objects)
        res = residuals(oc, sample, sed_dir, inc, filters, w)
        res.insert(0, "lib", label)
        res.to_csv(os.path.join(a.out, f"colors_{label}.csv"), index=False)
        for pair, g in res.groupby("pair"):
            p = g["pull"].dropna()
            summ.append({"lib": label, "pair": pair, "n_obj": g["name"].nunique(), "n": len(p),
                         "pull_med": p.median() if len(p) else np.nan,
                         "frac_abs_pull_gt2": (p.abs() > 2).mean() if len(p) else np.nan,
                         "lam_rest_med": float(g["lam_rest_1"].median())})
    s = pd.DataFrame(summ)
    s.to_csv(os.path.join(a.out, "colors_summary.csv"), index=False)
    with open(os.path.join(a.out, "colors_summary.md"), "w", encoding="utf-8") as f:
        f.write("# Colores de DES contra las bibliotecas (T2)\n\n")
        f.write(s.to_markdown(index=False, floatfmt=".2f"))
        f.write("\n\npull = (obs − mediana predicha) / hypot((p84 − p16)/2, error); "
                "fases |t| ≤ %.0f d observadas; pares a ≤ %.1f d.\n" % (a.phase_max, a.dt))
    print("ok", a.out)


if __name__ == "__main__":
    main()
