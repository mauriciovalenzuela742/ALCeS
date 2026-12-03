"""Relleno empírico UV/NIR (2026-12-02): forma espectral observada donde el NMF no tiene datos.

`fill_template` (export_snana.py) rellena los píxeles sin soporte con una forma de referencia
S(λ, fase) = ln F_ν, anclada en la fila medida más cercana. Hasta r4m S era la mediana de las Ic-BL
de V19. Aquí S = S_V19 + δ, con δ medido en espectros de Ic-BL con UV o NIR:

- cada espectro se pasa a reposo, se corrige por extinción y se promedia por fila de la grilla;
- para cada par de filas vecinas (j, j+1) se toma el incremento de ln F_ν − S_V19(fase del espectro);
- en cada fase, promedio de esos incrementos con kernel gaussiano en fase (σ = 7 d) dentro de cada
  SN y después entre SN (peso = kernel de la época más cercana), y se acumula hacia afuera desde
  `core`. Como se promedian incrementos, no importa la escala de cada espectro ni hay saltos en δ
  donde cambia el conjunto de SN. Sin espectros en un par, el incremento es 0 (forma de V19).
- Fuera de las fases observadas δ vale lo de la época más cercana (la evolución es la de V19).

Extinción: `mw` corrige solo la Vía Láctea (coherente con el resto del template, que no corrige el
host); `total` corrige también el host. Es la incertidumbre sistemática principal en el UV: de las
dos SN con UV, 2014ad tiene E(B−V)_host = 0.18 y 2002ap 0.008.

Uso (local, con los espectros crudos, que no están en git):
    python nmf/uvnir_fill.py --raw catalog/objects/raw --wave nmf.npz --b-shift -3 --out binned.csv
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "assemble"))
from mw_extinction import a_lambda  # noqa: E402

C_AA = 2.99792458e18
CORE = (3600.0, 8700.0)   # δ = 0 dentro: ahí manda el NMF
SIGMA_D = 7.0
MIN_SNR = 3.0
TRIGGER_2010BH = 55271.53                     # MJD del GRB 100316D; subida 8.0 d (Bufano+12)

W, N = "wiserep_uvnir/", "csp2_sesn_nir_spectra/x/SESNe_data/"
# sn: (z, E(B-V) MW, E(B-V) host, referencia de fase)
OBJ = {"2014ad": (0.005723, 0.04, 0.18, "B"), "2002ap": (0.002192, 0.071, 0.008, "B"),
       "2012ap": (0.0121, 0.045, 0.405, "B"), "1998bw": (0.0085, 0.06, 0.0, "B"),
       "2010bh": (0.0592, 0.12, 0.14, "bol")}
# 1998bw: fases de SOFI +8/+33/+51 d (Patat+01). 2002ap: −4.1 d, el signo se comprobó con la serie
# óptica (rms de forma 0.05 con el 31-ene, ≥ 0.17 desde el 6-feb). 2012ap: FIRE está también en
# CSP-II, se usa una sola vez. λ observadas: 2010bh < 3350 Å es ruido; FIRE < 8300 Å también.
SPEC = [("2014ad", W + "2014ad_2456735.5_HST_STIS_None.dat", 1.0, 1600, 10150),
        ("2014ad", W + "2014ad_2456741.5_HST_STIS_None.dat", 7.0, 1600, 10150),
        ("2002ap", W + "SN2002ap_2002-02-01_00-00-00_HST_STIS_None.dat", -4.1, 2255, 5700),
        ("2012ap", W + "SN2012ap_2012-03-03_00-43-12_Magellan-Baade_FIRE_None.flm", 13.9, 8300, 12500),
        ("2014ad", N + "SN2014ad_20140318_fire_Shahbandeh.fits", -1.0, 8300, 12500),
        ("2014ad", N + "SN2014ad_20140325_fire_Shahbandeh.fits", 6.2, 8300, 12500),
        ("2014ad", N + "SN2014ad_20140423_fire_Shahbandeh.fits", 35.0, 8300, 12500),
        ("2014ad", N + "SN2014ad_20140606_fire_Shahbandeh.fits", 79.0, 8300, 12500),
        ("1998bw", W + "1998bw_1998-05-18_00-00-00_ESO-NTT_Sofi_SUSPECT.dat", 8.0, 9430, 12500),
        ("1998bw", W + "1998bw_1998-06-12_00-00-00_ESO-NTT_Sofi_SUSPECT.dat", 33.0, 9430, 12500),
        ("1998bw", W + "1998bw_1998-06-30_00-00-00_ESO-NTT_Sofi_SUSPECT.dat", 51.0, 9430, 12500)]
# 2010bh: desde el 24-mar (antes domina la emisión de ruptura; Bufano+12). En abril 11 y 18 no se
# usa λ < 4000 Å: el azul se vuelve plano, probable luz del host, y sería la única SN tardía ahí.
SPEC += [("2010bh", W + f"2010bh_2010-{d}_00-00-00_VLT-UT2_X-Shooter_None.dat",
          (mjd - TRIGGER_2010BH) / 1.0592 - 8.0, 3350 if mjd < 55290 else 4000, 12500)
         for d, mjd in [("03-24", 55279), ("03-25", 55280), ("03-26", 55281), ("03-28", 55283),
                        ("03-30", 55285), ("04-01", 55287), ("04-11", 55297), ("04-18", 55304)]]


def read_spectrum(path):
    """(λ [Å], F_λ) de un ASCII de WISeREP o un FITS de CSP-II (λ en µm, flujo, error)."""
    if path.endswith(".fits"):
        from astropy.io import fits
        d = np.asarray(fits.getdata(path), float)
        return d[0] * 1e4, d[1]
    rows = []
    with open(path, errors="replace") as f:
        for ln in f:
            s = ln.replace(",", " ").split()
            try:
                rows.append((float(s[0]), float(s[1])))
            except (ValueError, IndexError):
                continue
    return np.array(rows).T


def bin_rows(lam, fnu, wave):
    """(ln F_ν, error de ln F_ν) por fila; NaN si la fila no está cubierta ≥ 70% o S/N < MIN_SNR.
    El error de la media sale de las diferencias entre píxeles vecinos (ruido, no rasgos)."""
    lw = np.log(wave)
    mid = 0.5 * (lw[1:] + lw[:-1])
    edges = np.exp(np.concatenate([[2 * lw[0] - mid[0]], mid, [2 * lw[-1] - mid[-1]]]))
    y, e = np.full(wave.size, np.nan), np.full(wave.size, np.nan)
    for j in range(wave.size):
        s = (lam >= edges[j]) & (lam < edges[j + 1]) & np.isfinite(fnu)
        lo, hi = max(edges[j], lam[0]), min(edges[j + 1], lam[-1])
        if s.sum() < 5 or (hi - lo) < 0.7 * (edges[j + 1] - edges[j]):
            continue
        # recorte de píxeles espurios (rayos cósmicos, telúricas)
        f = fnu[s]
        med = np.median(f)
        mad = 1.4826 * np.median(np.abs(f - med))
        f = f[np.abs(f - med) <= 4 * mad] if mad > 0 else f
        if f.size < 5:
            continue
        err = np.std(np.diff(f)) / np.sqrt(2 * f.size)
        if f.mean() > MIN_SNR * err and f.mean() > 0:
            y[j], e[j] = np.log(f.mean()), err / f.mean()
    return y, e


def build(raw, wave, b_shift=0.0):
    """Tabla larga (sn, spec, phase, wave, y_mw, y_total, err)."""
    out = []
    for sn, fn, ph, l0, l1 in SPEC:
        z, emw, eh, ref = OBJ[sn]
        lo, f = read_spectrum(os.path.join(raw, fn))
        ok = (lo >= l0) & (lo <= l1) & np.isfinite(f)
        lo, f = lo[ok], f[ok]
        fnu = f * lo ** 2 / C_AA * 10 ** (0.4 * a_lambda(lo, emw))
        lr = lo / (1 + z)
        y, e = bin_rows(lr, fnu, wave)
        host = 0.4 * np.log(10) * a_lambda(wave, eh)
        for j in np.flatnonzero(np.isfinite(y)):
            out.append((sn, os.path.basename(fn), ph + (b_shift if ref == "B" else 0.0), wave[j],
                        y[j], y[j] + host[j], e[j]))
    return pd.DataFrame(out, columns=["sn", "spec", "phase", "wave", "y_mw", "y_total", "err"])


class EmpiricalLogShape:
    """S(λ, fase) = base(fase) + δ; misma interfaz que `V19LogShape`: (n_λ, n_fase)."""

    def __init__(self, base, table, wave, ebv="mw", sigma=SIGMA_D, core=CORE, drop_sn=()):
        self.base, self.wave, self.sigma, self.core = base, np.asarray(wave), sigma, core
        self.inc = []                                   # (sn, fase, incrementos (n_λ − 1))
        t = table[~table["sn"].isin(list(drop_sn))]
        for (sn, _, ph), g in t.groupby(["sn", "spec", "phase"], sort=True):
            j = np.argmin(np.abs(np.log(g["wave"].to_numpy()[:, None] / self.wave)), axis=1)
            y = np.full(self.wave.size, np.nan)
            y[j] = g[f"y_{ebv}"].to_numpy()
            self.inc.append((sn, float(ph), np.diff(y - base(np.array([ph]))[:, 0])))

    def delta(self, phases):
        phases = np.atleast_1d(np.asarray(phases, float))
        n = self.wave.size
        num, den = np.zeros((n - 1, phases.size)), np.zeros((n - 1, phases.size))
        sns = np.array([s for s, _, _ in self.inc])
        ph = np.array([p for _, p, _ in self.inc])
        inc = np.array([d for _, _, d in self.inc])                       # (n_spec, n−1)
        lk = -0.5 * ((phases[None, :] - ph[:, None]) / self.sigma) ** 2   # (n_spec, n_fase)
        for j in range(n - 1):
            ok = np.isfinite(inc[:, j])
            if not ok.any():
                continue
            kk = np.exp(lk[ok] - lk[ok].max(axis=0))
            for sn in np.unique(sns[ok]):
                s = sns[ok] == sn
                k, w = kk[s].sum(axis=0), kk[s].max(axis=0)
                v = (kk[s] * inc[ok][s][:, [j]]).sum(axis=0) / np.maximum(k, 1e-300)
                num[j] += w * v
                den[j] += w
        step = np.where(den > 0, num / np.maximum(den, 1e-300), 0.0)
        out = np.zeros((n, phases.size))
        lo = int(np.searchsorted(self.wave, self.core[0]))                # primera fila del núcleo
        hi = int(np.searchsorted(self.wave, self.core[1], side="right")) - 1
        for j in range(lo - 1, -1, -1):
            out[j] = out[j + 1] - step[j]
        for j in range(hi + 1, n):
            out[j] = out[j - 1] + step[j - 1]
        return out

    def __call__(self, phases):
        return self.base(phases) + self.delta(phases)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--wave", required=True, help="nmf.npz (o components.npz) con `wave`")
    ap.add_argument("--b-shift", type=float, default=0.0,
                    help="fase del máximo B respecto del bolométrico (d), sumada a las fases en B")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    t = build(a.raw, np.load(a.wave)["wave"], a.b_shift)
    t.to_csv(a.out, index=False, float_format="%.6g")
    print(t.groupby(["sn", "spec"], sort=False).agg(phase=("phase", "first"), n=("wave", "size"),
          lo=("wave", "min"), hi=("wave", "max"), err=("err", "median")).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
