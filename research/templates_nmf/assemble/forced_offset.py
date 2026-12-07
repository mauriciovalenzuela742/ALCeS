"""Pérdida de flujo de la fotometría forzada de ZTF (ZFPS) y ATLAS según el desfase de la posición
pedida (2026-12-06, revisión ronda 1: R3 W1, DA M10).

Dos descargas de las mismas SN: con la posición redondeada a 6 cifras significativas
(`*_pos6g`, como se pidió al principio: hasta ~1.8″ de error) y con la posición mediana de las
alertas de ALeRCE (actual). En cada época común se mide el cociente de flujos viejo/nuevo y se
compara con lo que predice un ajuste de PSF gaussiana a posición fija: la amplitud ajustada a un
desfase δ es exp(−δ²/(4σ²)) de la verdadera (σ = FWHM/2.3548), es decir
    Δm = 2.5 log10(e) δ² / (4σ²) ≈ 1.505 (δ/FWHM)².

δ sale de las posiciones pedidas (encabezado de ZFPS; columnas RA/Dec de ATLAS). FWHM: `sciinpseeing`
de ZFPS; √(maj·min) × 1.86″ en ATLAS.

Uso: python assemble/forced_offset.py --out paper_results_dir
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import forced_phot as F  # noqa: E402

RAW = os.path.join(HERE, "..", "catalog", "objects", "raw")
ATLAS_PIX = 1.86            # ″/píxel (Tonry et al. 2018)
K_GAUSS = 2.5 * np.log10(np.e) * 2.3548 ** 2 / 4.0       # ≈ 1.505


def predicted_dm(delta, fwhm):
    """Δm esperado (mag, > 0 = pérdida) por un desfase δ con una PSF gaussiana de ese FWHM."""
    return K_GAUSS * (np.asarray(delta, float) / np.asarray(fwhm, float)) ** 2


def sep_arcsec(ra1, dec1, ra2, dec2):
    d = np.radians
    c = (np.sin(d(dec1)) * np.sin(d(dec2))
         + np.cos(d(dec1)) * np.cos(d(dec2)) * np.cos(d(ra1 - ra2)))
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600.0)


def ztf_requested(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    ra = float(re.search(r"Requested input R\.A\. = ([\d.+-]+)", txt).group(1))
    dec = float(re.search(r"Requested input Dec\. = ([\d.+-]+)", txt).group(1))
    return ra, dec


def ztf_pairs(sn, new_dir, old_dir, snr_min=10.0):
    pn, po = os.path.join(new_dir, f"{sn}.txt"), os.path.join(old_dir, f"{sn}.txt")
    n, o = F.read_ztf_fps(pn), F.read_ztf_fps(po)
    delta = sep_arcsec(*ztf_requested(pn), *ztf_requested(po))
    key = ["jd", "filter", "field", "ccdid"]
    m = n.merge(o[key + ["forcediffimflux"]], on=key, suffixes=("", "_old"))
    m = m[(m["forcediffimflux"] / m["forcediffimfluxunc"] >= snr_min)
          & (m["forcediffimflux"] > 0) & (m["procstatus"].astype(str) == "0")]
    return pd.DataFrame({"sn": sn, "service": "ZTF", "band": m["filter"], "delta": delta,
                         "fwhm": m["sciinpseeing"].astype(float),
                         "ratio": m["forcediffimflux_old"] / m["forcediffimflux"],
                         "snr": m["forcediffimflux"] / m["forcediffimfluxunc"]})


def atlas_pairs(sn, new_dir, old_dir, snr_min=10.0):
    n = F.read_atlas(open(os.path.join(new_dir, f"{sn}.txt")).read())
    o = F.read_atlas(open(os.path.join(old_dir, f"{sn}.txt")).read())
    m = n.merge(o[["Obs", "uJy", "RA", "Dec"]], on="Obs", suffixes=("", "_old"))
    m = m[(m["uJy"] / m["duJy"] >= snr_min) & (m["uJy"] > 0) & (m["err"] == 0)]
    if m.empty:
        return pd.DataFrame()
    delta = np.array([sep_arcsec(a, b, c, d) for a, b, c, d in
                      zip(m["RA"], m["Dec"], m["RA_old"], m["Dec_old"])])
    return pd.DataFrame({"sn": sn, "service": "ATLAS", "band": m["F"], "delta": delta,
                         "fwhm": np.sqrt(m["maj"] * m["min"]) * ATLAS_PIX,
                         "ratio": m["uJy_old"] / m["uJy"], "snr": m["uJy"] / m["duJy"]})


def summarize(d, bins=(0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 1.0)):
    d = d[np.isfinite(d["ratio"]) & (d["ratio"] > 0) & np.isfinite(d["fwhm"])
          & (d["fwhm"] > 0)].copy()
    d["x"] = d["delta"] / d["fwhm"]
    d["dm"] = -2.5 * np.log10(d["ratio"].clip(lower=1e-3))
    d["dm_pred"] = predicted_dm(d["delta"], d["fwhm"])
    d["xbin"] = pd.cut(d["x"], bins)
    g = d.groupby(["service", "xbin"], observed=True)
    out = g.agg(n_ep=("dm", "size"), n_sn=("sn", "nunique"), delta_med=("delta", "median"),
                dm_med=("dm", "median"), dm_p16=("dm", lambda v: np.percentile(v, 16)),
                dm_p84=("dm", lambda v: np.percentile(v, 84)), dm_pred_med=("dm_pred", "median"))
    return d, out.reset_index()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--snr-min", type=float, default=10.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for service, fn, new, old in (("ZTF", ztf_pairs, "ztf_fps", "ztf_fps_pos6g"),
                                  ("ATLAS", atlas_pairs, "atlas_fp", "atlas_fp_pos6g")):
        nd, od = os.path.join(a.raw, new), os.path.join(a.raw, old)
        for f in sorted(set(os.listdir(nd)) & set(os.listdir(od))):
            try:
                rows.append(fn(f[:-4], nd, od, a.snr_min))
            except Exception as e:  # archivo vacío o sin épocas comunes
                print(f"{service} {f}: {e}")
    d, tab = summarize(pd.concat([r for r in rows if len(r)], ignore_index=True))
    d.drop(columns="xbin").to_csv(os.path.join(a.out, "epochs.csv"), index=False,
                                  float_format="%.5g")
    with open(os.path.join(a.out, "forced_offset.md"), "w", encoding="utf-8") as f:
        f.write("# Pérdida de flujo según el desfase de la posición pedida (épocas con S/N ≥ "
                f"{a.snr_min:g})\n\nΔm = −2.5 log10(flujo con posición redondeada / flujo con "
                "posición exacta); predicción de PSF gaussiana: 1.505 (δ/FWHM)².\n\n")
        f.write(tab.to_string(index=False, float_format=lambda x: f"{x:.3g}") + "\n\n")
        for s, g in d.groupby("service"):
            ok = g["delta"] > 0.3
            r = np.corrcoef(g["dm_pred"][ok], g["dm"][ok])[0, 1] if ok.sum() > 3 else np.nan
            x2 = (g["x"] ** 2)[g["x"] > 0.1]
            c = float(np.sum(g["dm"][g["x"] > 0.1] * x2) / np.sum(x2 ** 2))
            f.write(f"{s}: ajuste Δm = c (δ/FWHM)², c = {c:.2f} (gaussiana: {K_GAUSS:.2f}). ")
            f.write(f"{g['sn'].nunique()} SN, {len(g)} épocas; δ mediano "
                    f"{g.groupby('sn')['delta'].first().median():.2f}″, máximo "
                    f"{g['delta'].max():.2f}″; Δm mediana (δ > 0.3″) {g['dm'][ok].median():.3f} "
                    f"frente a {g['dm_pred'][ok].median():.3f} predicho; r(pred, obs) = {r:.2f}\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(5.5, 4), constrained_layout=True)
        xs = np.linspace(0, 1.0, 100)
        for (s, col, mk) in (("ZTF", "#257de0", "o"), ("ATLAS", "#f47230", "s")):
            t = tab[tab["service"] == s]
            x = [iv.mid for iv in t["xbin"]]
            ax.errorbar(x, t["dm_med"], yerr=[t["dm_med"] - t["dm_p16"], t["dm_p84"] - t["dm_med"]],
                        color=col, marker=mk, ls="none", capsize=3, label=f"{s} (median, 16–84%)")
        ax.plot(xs, predicted_dm(xs, 1.0), color="#1a1a1a", lw=1.5,
                label="Gaussian PSF: $1.505\\,(\\delta/\\mathrm{FWHM})^2$")
        ax.set_xlabel(r"offset of the requested position $\delta$ / FWHM")
        ax.set_ylabel(r"flux loss $\Delta m$ [mag]")
        ax.legend(frameon=False, fontsize=8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(a.out, f"fig_forced_offset.{ext}"), dpi=200)
    except Exception as e:
        print("sin figura:", e)
    print(open(os.path.join(a.out, "forced_offset.md"), encoding="utf-8").read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
