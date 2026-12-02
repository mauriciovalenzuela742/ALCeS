"""Curvas de luz de simulaciones SNANA (FITS HEAD/PHOT), para comparar modelos a ojo (2026-11-26).

Uso:
    python nmf/plot_sim_lcs.py --sim DIR_NMF/PREFIJO DIR_V19/PREFIJO --label NMF V19 --out DIR
Cada `--sim` es la ruta sin el sufijo `_HEAD.FITS` / `_PHOT.FITS`. Escribe:
- `lcs_<label>.png`: 12 eventos al azar que pasan el trigger, con z < `--zmax`: puntos FLUXCAL ± error
  y la curva del modelo sin ruido (SIM_MAGOBS) por banda, contra días observados desde SIM_PEAKMJD.
- `shape_compare.png`: magnitud absoluta efectiva del modelo (SIM_MAGOBS − SIM_DLMU) en la banda i,
  para eventos que pasan el trigger con z en `--zband` (≈ 5800–6800 Å en reposo), contra la fase en
  reposo: mediana y 16–84% por modelo.
Imprime, por modelo, cuántos eventos tienen épocas antes de la explosión y su flujo relativo al
máximo (el defecto de la subida de los SED).
"""
import argparse
import os

import numpy as np

BANDS = "ugrizY"
COLORS = dict(zip(BANDS, ["#7b3294", "#1f78b4", "#33a02c", "#ff7f00", "#e31a1c", "#6a3d2a"]))
ZP = 31.4  # FLUXCAL de estas simulaciones en nJy (ajuste FLUXCAL vs SIM_MAGOBS: 31.40)


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def load(prefix):
    from astropy.io import fits
    head = fits.open(prefix + "_HEAD.FITS")[1].data
    phot = fits.open(prefix + "_PHOT.FITS", memmap=True)[1].data
    return head, phot


def lightcurve(head, phot, i):
    lo, hi = int(head["PTROBS_MIN"][i]) - 1, int(head["PTROBS_MAX"][i])
    p = phot[lo:hi]
    ok = p["MJD"] > 0
    band = np.array([_s(b).strip()[-1:] for b in p["BAND"][ok]])
    return (np.asarray(p["MJD"][ok], float), band, np.asarray(p["FLUXCAL"][ok], float),
            np.asarray(p["FLUXCALERR"][ok], float), np.asarray(p["SIM_MAGOBS"][ok], float))


def triggered(head):
    return (np.asarray(head["SIM_SEARCHEFF_MASK"]).astype(int) & 1) > 0


def plot_examples(head, phot, label, zmax, out, n=12, seed=1):
    import matplotlib.pyplot as plt
    z = np.asarray(head["SIM_REDSHIFT_CMB"], float)
    idx = np.flatnonzero(triggered(head) & (z < zmax))
    rng = np.random.default_rng(seed)
    pick = rng.choice(idx, size=min(n, idx.size), replace=False)
    pick = pick[np.argsort(z[pick])]
    fig, axes = plt.subplots(3, 4, figsize=(15, 9))
    for ax, i in zip(axes.ravel(), pick):
        mjd, band, f, e, m = lightcurve(head, phot, i)
        t = mjd - float(head["SIM_PEAKMJD"][i])
        for b in BANDS:
            s = band == b
            if not s.any():
                continue
            ax.errorbar(t[s], f[s], e[s], fmt="o", ms=2.5, color=COLORS[b], alpha=0.5, lw=0.6)
            o = np.argsort(t[s])
            tt, mm = t[s][o], m[s][o]
            good = mm < 90
            ax.plot(tt[good], 10 ** (-0.4 * (mm[good] - ZP)), color=COLORS[b], lw=1, label=b)
        texp = float(head["SIM_MJD_EXPLODE"][i]) - float(head["SIM_PEAKMJD"][i])
        ax.axvline(texp, color="k", ls=":", lw=0.8)
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_xlim(-60, 150)
        ax.set_title(f"SNID {head['SNID'][i]}  z={z[i]:.2f}  SED {head['SIM_TEMPLATE_INDEX'][i]}",
                     fontsize=8)
    axes[0, 0].legend(fontsize=7, ncol=3)
    for ax in axes[-1]:
        ax.set_xlabel("días (observador) desde el máximo")
    for ax in axes[:, 0]:
        ax.set_ylabel("FLUXCAL [nJy]")
    fig.suptitle(f"{label}: 12 eventos al azar que pasan el trigger, z < {zmax}. "
                 "Línea = modelo sin ruido; punteada = explosión", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"lcs_{label}.png"), dpi=100)
    plt.close(fig)


def model_shape(head, phot, zband, band="i", grid=np.arange(-40, 121, 2.0)):
    """(grid, curvas[n, grid], flujo antes de la explosión / máximo por evento)."""
    z = np.asarray(head["SIM_REDSHIFT_CMB"], float)
    idx = np.flatnonzero(triggered(head) & (z >= zband[0]) & (z < zband[1]))
    rows, pre = [], []
    for i in idx:
        mjd, b, _, _, m = lightcurve(head, phot, i)
        s = (b == band) & (m < 90)
        if s.sum() < 5:
            continue
        ph = (mjd[s] - float(head["SIM_PEAKMJD"][i])) / (1 + z[i])
        o = np.argsort(ph)
        ph, mm = ph[o], m[s][o] - float(head["SIM_DLMU"][i])
        rows.append(np.interp(grid, ph, mm, left=np.nan, right=np.nan))
        texp = (float(head["SIM_MJD_EXPLODE"][i]) - float(head["SIM_PEAKMJD"][i])) / (1 + z[i])
        f = 10 ** (-0.4 * mm)
        before = ph < texp
        if before.any():
            pre.append(float(f[before].max() / f.max()))
    return grid, np.array(rows), np.array(pre)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", nargs="+", required=True)
    ap.add_argument("--label", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--zmax", type=float, default=0.4)
    ap.add_argument("--zband", type=float, nargs=2, default=[0.1, 0.3])
    args = ap.parse_args(argv)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(args.out, exist_ok=True)
    fig, ax = plt.subplots(1, 1, figsize=(7, 4.5))
    for prefix, lab, col in zip(args.sim, args.label, ["C0", "C3", "C2"]):
        head, phot = load(prefix)
        plot_examples(head, phot, lab, args.zmax, args.out)
        grid, rows, pre = model_shape(head, phot, args.zband)
        med = np.nanmedian(rows, 0)
        lo, hi = np.nanpercentile(rows, [16, 84], 0)
        ax.plot(grid, med, color=col, label=f"{lab} (n={len(rows)})")
        ax.fill_between(grid, lo, hi, color=col, alpha=0.2)
        # Ancho a media altura de la curva mediana (0.75 mag bajo el máximo).
        pk = np.nanmin(med)
        half = med <= pk + 0.75
        rise = -grid[half & (grid < 0)].min() if (half & (grid < 0)).any() else np.nan
        dec = grid[half & (grid > 0)].max() if (half & (grid > 0)).any() else np.nan
        print(f"{lab}: n={len(rows)}; mediana: M_i máx {pk:.2f}, t½ subida {rise:.0f} d, "
              f"caída {dec:.0f} d; con épocas antes de la explosión: {pre.size}, flujo ahí / "
              f"máximo: mediana {np.median(pre) if pre.size else np.nan:.2f}, "
              f"máx {pre.max() if pre.size else np.nan:.2f}", flush=True)
    ax.invert_yaxis()
    ax.set_xlabel("fase en reposo desde el máximo [d]")
    ax.set_ylabel("SIM_MAGOBS − SIM_DLMU, banda i")
    ax.set_title(f"Modelo sin ruido, eventos que pasan el trigger, {args.zband[0]} ≤ z < "
                 f"{args.zband[1]}", fontsize=9)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "shape_compare.png"), dpi=110)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
