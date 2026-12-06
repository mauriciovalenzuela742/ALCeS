"""Fecha de explosión de las Ic-BL del template NMF y tiempo de subida hasta el máximo bolométrico.

Uso:
    python assemble/explosion_epochs.py --objects nmf/out/icbl_alt/stretch2_sinslsn/icbl/objects.csv
           [--out assemble/out/explosion] [--plot]

Por qué (2026-12-02): el exportador a SNANA necesita una subida desde flujo 0. Fijarla con la
pendiente del template no funciona (antes de ~−10 d el template es relleno del GP), así que la
fecha de explosión se mide donde hay datos y el tiempo de subida se calibra contra t₋½.

Fuentes:
- ZTF (BTS): ajuste conjunto a la subida temprana de
  * ATLAS forzado c, o (`out/ztf_icbl/photometry_forced.csv`, línea base ya restada, µJy, con
    flujos negativos);
  * detecciones de alertas de ALeRCE g, r (isdiffpos=1, no dubious) y
  * no detecciones de ALeRCE (diffmaglim, 5σ) como flujo 0 ± lim/5,
  * ZTF FPS g, r (mismo archivo, survey ZTF; 2026-12-05): donde existe reemplaza a las alertas y
    no detecciones de esa banda, y puede adelantar la primera detección como ATLAS,
  con F_b(t) = A_b (t − t_exp)² para t > t_exp y 0 antes (A_b ≥ 0 libre por banda). Se usan las
  épocas desde 30 d antes de la primera detección hasta que la banda llega al 50% de su máximo
  observado (la misma parte de la curva que reemplaza el exportador). χ²(t_exp) en una grilla de
  0.1 d; intervalo de 68% con Δχ² = 1 (χ² reescalado por χ²_ν si es > 1).
  Calidad `fit` si hay ≥ 3 puntos con S/N ≥ 3 en la subida y alguna época sin detección a menos
  de 10 d antes de la primera detección; `cota` si solo vale última no detección < t_exp <
  primera detección (hueco ≤ 10 d); si no, `sin_datos`.
- PTF/iPTF: Taddia et al. 2019 (A&A 621, A71), tabla 3: t_explo de un ajuste a SN 1998bw
  estirada, ±2 d.
- CfA, CSP y el resto: sin fecha (no hay datos previos al descubrimiento en este repo).

Tiempo de subida en reposo hasta el máximo pseudo-bolométrico de la corrida:
    t_rise = (t0 + t_peak_bol (1 + z) − t_exp) / (1 + z).

Salida: `<out>/explosion.csv` (una fila por objeto de la corrida) y, con `--plot`,
`<out>/rise_fits.png` (ajustes ZTF) y `<out>/rise_vs_thalf.png`.
"""
import argparse
import json
import os
import re
import sys
import tarfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "catalog", "objects", "scripts"))
from _common import RAW  # noqa: E402

UJY_ZP = 23.9
PRE = 30.0          # días antes de la primera detección que entran al ajuste
EARLY_MAX = 10.0    # ATLAS puede adelantar la primera detección a lo sumo esto
FRAC = 0.5          # hasta que la banda llega a esta fracción de su máximo
N_EXP = 2.0
STEP = 0.1
MAX_GAP = 10.0      # hueco máximo última no detección → primera detección
TADDIA_ERR = 2.0
ALERCE_BANDS = {1: "ztfg", 2: "ztfr"}


# ------------------------------------------------------------------------------- datos ZTF
def alerce_points(path, t_first):
    """Detecciones (µJy) y no detecciones (0 ± lim/5) de ALeRCE alrededor de la subida."""
    with open(path, encoding="utf-8") as f:
        lc = json.load(f)
    rows = []
    d = pd.DataFrame(lc.get("detections", []))
    if not d.empty:
        d = d[(d["isdiffpos"] == 1) & (~d["dubious"].astype(bool)) & d["fid"].isin(ALERCE_BANDS)]
        d = d.dropna(subset=["mag", "e_mag"])
        f = 10 ** (-0.4 * (d["mag"].to_numpy(float) - UJY_ZP))
        rows.append(pd.DataFrame({"mjd": d["mjd"].to_numpy(float),
                                  "band": d["fid"].map(ALERCE_BANDS).to_numpy(),
                                  "flux": f, "err": f * d["e_mag"].to_numpy(float) / 1.0857,
                                  "kind": "det"}))
    n = pd.DataFrame(lc.get("non_detections", []))
    if not n.empty:
        n = n[n["fid"].isin(ALERCE_BANDS)].dropna(subset=["diffmaglim"])
        lim = 10 ** (-0.4 * (n["diffmaglim"].to_numpy(float) - UJY_ZP))
        rows.append(pd.DataFrame({"mjd": n["mjd"].to_numpy(float),
                                  "band": n["fid"].map(ALERCE_BANDS).to_numpy(),
                                  "flux": 0.0, "err": lim / 5.0, "kind": "nondet"}))
    rows = [r for r in rows if not r.empty]
    if not rows:
        return pd.DataFrame()
    out = pd.concat(rows, ignore_index=True)
    return out[(out["mjd"] > t_first - PRE - 1) & (out["mjd"] < t_first + 200)]


def rise_window(d):
    """Épocas de cada banda hasta que llega a FRAC de su máximo (S/N ≥ 5)."""
    keep = []
    for _, g in d.groupby("band"):
        good = g[(g["flux"] / g["err"] >= 5)]
        if good.empty:
            continue
        reach = good[good["flux"] >= FRAC * good["flux"].max()]["mjd"].min()
        keep.append(g[g["mjd"] <= reach])
    return pd.concat(keep, ignore_index=True) if keep else d.iloc[:0]


def chi2_curve(d, grid, n=N_EXP):
    """χ²(t_exp) con A_b ≥ 0 analítico por banda."""
    chi = np.zeros(grid.size)
    for _, g in d.groupby("band"):
        t, f, w = g["mjd"].to_numpy(), g["flux"].to_numpy(), 1.0 / g["err"].to_numpy() ** 2
        x = np.clip(t[None, :] - grid[:, None], 0, None) ** n          # (grid, pts)
        sxx = (w * x * x).sum(1)
        sxf = (w * x * f).sum(1)
        a = np.clip(sxf / np.where(sxx > 0, sxx, 1.0), 0, None)
        chi += (w * (f[None, :] - a[:, None] * x) ** 2).sum(1)
    return chi


def first_detection(d, t_alert):
    """Primera detección: la alerta de ZTF, o antes una de ATLAS (S/N ≥ 5) si cae a ≤ `EARLY_MAX`
    días de la alerta y sigue una racha (≥ 2 puntos de ATLAS hasta la alerta, ≥ 60% con
    S/N ≥ 3). Sin la racha, un punto suelto a 5σ (frecuente en ATLAS) adelantaba la primera
    detección 20–50 d en 2026-12-02."""
    a = d[d["kind"].isin(["atlas", "ztffp"]) & (d["mjd"] >= t_alert - EARLY_MAX)
          & (d["mjd"] < t_alert)]
    a = a.sort_values("mjd")
    snr = (a["flux"] / a["err"]).to_numpy()
    t = a["mjd"].to_numpy()
    for i in np.flatnonzero(snr >= 5):
        tail = snr[i:]
        if tail.size >= 2 and (tail >= 3).mean() >= 0.6:
            return float(t[i])
    return t_alert


def fit_ztf(d, t_first):
    """(t_exp, err_lo, err_hi, calidad, n con S/N ≥ 3 en la subida, última no detección)."""
    pre = d[d["mjd"] < t_first - 0.01]
    nd = pre[(pre["flux"] / pre["err"] < 3)]
    t_last = float(nd["mjd"].max()) if not nd.empty else np.nan
    gap_ok = np.isfinite(t_last) and (t_first - t_last) <= MAX_GAP
    w = rise_window(d)
    nsnr = int(((w["flux"] / w["err"]) >= 3).sum())
    if nsnr < 3 or not gap_ok:
        if gap_ok:
            mid = 0.5 * (t_last + t_first)
            return mid, mid - t_last, t_first - mid, "cota", nsnr, t_last
        return np.nan, np.nan, np.nan, "sin_datos", nsnr, t_last
    grid = np.arange(t_first - PRE, t_first + STEP / 2, STEP)
    chi = chi2_curve(w, grid)
    dof = max(len(w) - 1 - w["band"].nunique(), 1)
    chi = chi / max(chi.min() / dof, 1.0)
    i = int(np.argmin(chi))
    if i >= grid.size - 2:
        # El mínimo pega en la primera detección: la subida es menos curva que t², el ajuste no
        # informa y queda solo la cota de las no detecciones.
        mid = 0.5 * (t_last + t_first)
        return mid, mid - t_last, t_first - mid, "cota", nsnr, t_last
    inside = grid[chi <= chi[i] + 1.0]
    return (float(grid[i]), float(grid[i] - inside.min()), float(inside.max() - grid[i]), "fit",
            nsnr, t_last)


# ------------------------------------------------------------------------------- PTF
def taddia19(raw):
    """{sn: t_explo MJD} de la tabla 3 de Taddia+19 (fuente LaTeX de arXiv:1811.09544)."""
    tgz = os.path.join(raw, "iptf_icbl_taddia19", "arXiv_1811.09544.tar.gz")
    out = {}
    with tarfile.open(tgz) as tf:
        for m in tf.getmembers():
            if not m.name.endswith(".tex"):
                continue
            tex = tf.extractfile(m).read().decode("utf-8", "replace")
            s = tex.find(r"\label{tab:contardo_r}")
            if s < 0:
                continue
            body = tex[tex.find(r"\startdata", s):tex.find(r"\enddata", s)]
            for ln in body.splitlines():
                cells = [c.strip() for c in ln.replace("\\\\", "").split("&")]
                if len(cells) == 8 and re.match(r"i?PTF\d", cells[0]):
                    out[cells[0]] = float(cells[7]) - 2400000.5
    return out


# ------------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--objects", required=True, help="objects.csv de run_grid (con t_peak_bol)")
    ap.add_argument("--forced",
                    default=os.path.join(HERE, "out", "ztf_icbl", "photometry_forced.csv"))
    ap.add_argument("--sample", default=os.path.join(HERE, "out", "ztf_icbl", "sample.csv"))
    ap.add_argument("--out", default=os.path.join(HERE, "out", "explosion"))
    ap.add_argument("--plot", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)

    obj = pd.read_csv(args.objects)
    if "in_bolstretch2" in obj:
        obj = obj[obj["in_bolstretch2"].astype(str) == "True"]
    forced = pd.read_csv(args.forced) if os.path.exists(args.forced) else pd.DataFrame()
    sample = pd.read_csv(args.sample).set_index("sn")
    tad = taddia19(RAW)
    print(f"Taddia+19: {len(tad)} fechas de explosión")
    rows, fits = [], {}
    for o in obj.itertuples():
        z = float(o.z)
        t_peak = float(o.t0_mjd) + float(o.t_peak_bol) * (1 + z)
        r = {"sn": o.sn, "survey": o.survey, "z": z, "t_peak_bol_mjd": t_peak,
             "t_rise_half": o.t_rise_half, "t_exp_mjd": np.nan, "err_lo": np.nan,
             "err_hi": np.nan, "method": "sin_datos", "n_rise": 0, "t_last_nondet": np.nan}
        if o.sn in tad:
            r.update(t_exp_mjd=tad[o.sn], err_lo=TADDIA_ERR, err_hi=TADDIA_ERR, method="taddia19")
        elif o.sn in sample.index and np.isfinite(sample.loc[o.sn, "first_det_mjd"]):
            t_first = float(sample.loc[o.sn, "first_det_mjd"])
            parts = []
            path = os.path.join(RAW, "ztf_bts_alerce", f"{o.sn}.json")
            if os.path.exists(path):
                parts.append(alerce_points(path, t_first))
            if not forced.empty:
                f = forced[forced["sn"] == o.sn]
                f = f[(f["mjd"] > t_first - PRE - 1) & (f["mjd"] < t_first + 200)]
                # ZTF FPS (2026-12-05): en sus bandas reemplaza a las alertas (detecciones y
                # límites) con flujo medido en todas las épocas, también antes de la alerta.
                fz = f[f["survey"] == "ZTF"]
                if parts and not fz.empty:
                    parts[0] = parts[0][~parts[0]["band"].isin(set(fz["band"]))]
                for kind, g in (("atlas", f[f["survey"] == "ATLAS"]), ("ztffp", fz)):
                    parts.append(pd.DataFrame({"mjd": g["mjd"], "band": g["band"],
                                               "flux": g["fnu_ujy"], "err": g["fnu_err_ujy"],
                                               "kind": kind}))
            parts = [p for p in parts if not p.empty]
            if parts:
                d = pd.concat(parts, ignore_index=True)
                t1 = first_detection(d, t_first)
                d = d[d["mjd"] >= t1 - PRE]
                te, lo, hi, q, n, tl = fit_ztf(d, t1)
                r.update(t_exp_mjd=te, err_lo=lo, err_hi=hi, method=q, n_rise=n, t_last_nondet=tl,
                         t_first_det=t1)
                fits[o.sn] = (d, te, t1)
        r["t_rise_rest"] = (t_peak - r["t_exp_mjd"]) / (1 + z)
        rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(args.out, "explosion.csv"), index=False, float_format="%.10g")

    print(res.groupby(["survey", "method"]).size().to_string())
    ok = res[res["method"].isin(["fit", "taddia19", "cota"]) & np.isfinite(res["t_rise_rest"])]
    print(f"\ncon fecha: {len(ok)} de {len(res)}")
    for m, g in ok.groupby("method"):
        q = g["t_rise_rest"].quantile([0.16, 0.5, 0.84]).round(1).tolist()
        e = (0.5 * (g["err_lo"] + g["err_hi"]) / (1 + g["z"])).median()
        print(f"  t_rise en reposo ({m}, n={len(g)}): 16/50/84% = {q}; error mediano {e:.1f} d")
    both = ok[np.isfinite(ok["t_rise_half"]) & (ok["t_rise_rest"] > 0)]
    if len(both) >= 5:
        c = both["t_rise_rest"] / both["t_rise_half"]
        print(f"  c = t_rise / t₋½ (n={len(both)}): mediana {c.median():.2f}, "
              f"16–84% {c.quantile(0.16):.2f}–{c.quantile(0.84):.2f}; Spearman "
              f"{both['t_rise_rest'].corr(both['t_rise_half'], 'spearman'):.2f}")
    neg = ok[ok["t_rise_rest"] <= 0]
    if len(neg):
        print(f"  ojo: {len(neg)} con t_rise ≤ 0 (máximo de la corrida antes de la explosión): "
              + ", ".join(neg["sn"]))
    if args.plot:
        plot(res, fits, args.out)
    return 0


def plot(res, fits, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"ztfg": "C2", "ztfr": "C3", "atlasc": "C0", "atlaso": "C1"}
    sel = res[res["method"] == "fit"]["sn"].tolist()[:24]
    nc = 6
    nr = max(int(np.ceil(len(sel) / nc)), 1)
    fig, axes = plt.subplots(nr, nc, figsize=(3 * nc, 2.4 * nr), squeeze=False)
    for ax, sn in zip(axes.ravel(), sel):
        d, te, t1 = fits[sn]
        w = rise_window(d)
        for b, g in d.groupby("band"):
            g = g[g["mjd"] < t1 + 40]
            nd = (g["kind"] == "nondet").to_numpy()
            ax.errorbar(g["mjd"][~nd] - t1, g["flux"][~nd], g["err"][~nd], fmt=".", ms=3,
                        color=col.get(b, "k"), alpha=0.5, lw=0.5)
            ax.plot(g["mjd"][nd] - t1, 5 * g["err"][nd], "v", ms=3, color=col.get(b, "k"),
                    alpha=0.5)
            gw = w[w["band"] == b]
            if len(gw):
                x = np.clip(gw["mjd"].to_numpy() - te, 0, None) ** N_EXP
                wt = 1 / gw["err"].to_numpy() ** 2
                a = max((wt * x * gw["flux"].to_numpy()).sum() / max((wt * x * x).sum(), 1e-30), 0)
                tt = np.linspace(te, gw["mjd"].max(), 50)
                ax.plot(tt - t1, a * (tt - te) ** N_EXP, color=col.get(b, "k"), lw=1)
        ax.axvline(te - t1, color="k", ls=":", lw=0.8)
        ax.set_xlim(-PRE, 40)
        top = d[(d["kind"] != "nondet") & (d["mjd"] < t1 + 40)]["flux"]
        if len(top):
            ax.set_ylim(-0.15 * top.max(), 1.2 * top.max())
        ax.set_title(sn, fontsize=8)
    for ax in axes.ravel()[len(sel):]:
        ax.axis("off")
    fig.supxlabel("días (observador) desde la primera detección")
    fig.supylabel("flujo [µJy]")
    fig.suptitle("Subida F ∝ (t − t_exp)²: ATLAS c/o, ALeRCE g/r; ▼ no detecciones (5σ); "
                 "punteada = t_exp", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "rise_fits.png"), dpi=90)
    plt.close(fig)

    ok = res[res["method"].isin(["fit", "taddia19", "cota"]) & np.isfinite(res["t_rise_half"])
             & (res["t_rise_rest"] > 0)]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for m, mk in (("fit", "o"), ("taddia19", "s"), ("cota", "^")):
        g = ok[ok["method"] == m]
        ax[0].errorbar(g["t_rise_half"], g["t_rise_rest"],
                       yerr=[g["err_lo"] / (1 + g["z"]), g["err_hi"] / (1 + g["z"])],
                       fmt=mk, ms=4, lw=0.6, label=f"{m} ({len(g)})")
    if len(ok):
        xx = np.linspace(0, ok["t_rise_half"].max() * 1.1, 10)
        c = (ok["t_rise_rest"] / ok["t_rise_half"]).median()
        ax[0].plot(xx, c * xx, "k--", lw=0.8, label=f"t_rise = {c:.2f} t₋½")
    ax[0].set_xlabel("t₋½ de la corrida NMF [d, reposo]")
    ax[0].set_ylabel("t_rise hasta el máximo bolométrico [d, reposo]")
    ax[0].legend(fontsize=8)
    allr = res[res["method"].isin(["fit", "taddia19", "cota"]) & (res["t_rise_rest"] > 0)]
    ax[1].hist([allr[allr["method"] == m]["t_rise_rest"] for m in ("fit", "taddia19", "cota")],
               bins=np.arange(0, 41, 2), stacked=True, label=["fit", "taddia19", "cota"])
    ax[1].set_xlabel("t_rise [d, reposo]")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "rise_vs_thalf.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
