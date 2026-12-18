"""Puntos sintéticos de los espectros UV de HST de Ic-BL, para la prueba aparte "con HST" (2026-12-18).

Cada visita con UV y óptico en el mismo espectro combinado (HASP `cspec`) da magnitudes AB de caja en
λ de reposo: bines UV (1900–3100 Å, ±100 Å) y referencias B (4392 Å) y V (5468 Å), ±150 Å. Se usan
como "filtros" en `nmf/uv_calib.py` (survey HST: referencias V y B), igual que Swift.

- SN 2002ap, STIS G140L+G230LB+G430L, MJD 52306.86 (programa 9114). Está en r8: fase desde su template.
- SN 2014ad, STIS G230L+G430L+G750L, MJD 56735.5 y 56741.4 (programa 13351, Kwok+22). No está en r8:
  fase desde el máximo en B (MJD 56735.11, inventario).
Un bin con S/N < 3 (o flujo ≤ 0) se descarta; no hay cotas. E(B−V): solo la Vía Láctea; el polvo del
huésped (2014ad: total 0.22) lo cancela el residuo sin enrojecimiento de uv_calib.

Uso:  python uv/build_icbl_uv_hst.py --out uv/icbl_uv_data_hst.csv
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TNMF = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(TNMF, "assemble"))
from mw_extinction import a_lambda  # noqa: E402

RAW = os.path.join(TNMF, "catalog", "objects", "raw", "hst_uv_icbl")
ZEXT = os.path.join(TNMF, "..", "..", "paper", "icbl_nmf", "results", "zext", "data")
C_AA = 2.99792458e18
UV_BINS = [1900.0, 2100.0, 2300.0, 2500.0, 2700.0, 2900.0, 3100.0]
HALF_UV, HALF_OPT = 100.0, 150.0
REF = {"B": 4392.0, "V": 5468.0}
MIN_SNR = 3.0

# sn, archivo, MJD, z, E(B−V)_MW, nombre r8 (o None), MJD del máximo en B (si no está en r8)
VISITS = [
    ("2002ap", "sn2002ap/hasp/hst_9114_stis_sn2002ap_sg140l-g230lb-g430l_o6gl40_cspec.fits", 52306.86, 0.002192, 0.071, "2002ap", None),
    ("2014ad", "sn2014ad/hasp/hst_13351_stis_sn-mrk1309_sg230l-g430l-g750l_ocb301_cspec.fits", 56735.49, 0.005723, 0.0, None, 56735.11),
    ("2014ad", "sn2014ad/hasp/hst_13351_stis_sn-mrk1309_sg230l-g430l-g750l_ocb302_cspec.fits", 56741.40, 0.005723, 0.0, None, 56735.11),
]


def _box(w, f, e, c, half):
    m = (w >= c - half) & (w <= c + half) & np.isfinite(f) & np.isfinite(e)
    if m.sum() < 3:
        return np.nan, np.nan
    return float(np.mean(f[m])), float(np.sqrt(np.sum(e[m] ** 2)) / m.sum())


def points_from_spectrum(path, sn, z, ebv_mw, mjd, phase, phase_src):
    from astropy.io import fits
    d = fits.open(path)[1].data
    w = np.ravel(d["WAVELENGTH"]).astype(float)
    flam = np.ravel(d["FLUX"]).astype(float)
    err = np.ravel(d["ERROR"]).astype(float)
    k = 10 ** (0.4 * a_lambda(w, ebv_mw))                                  # quita la Vía Láctea
    flam, err = flam * k, err * k
    wr = w / (1 + z)
    fnu, enu = flam * w ** 2 / C_AA, err * w ** 2 / C_AA
    rows = []
    for name, c, half in ([(f"S{int(b)}", b, HALF_UV) for b in UV_BINS] +
                          [(n, v, HALF_OPT) for n, v in REF.items()]):
        fm, em = _box(wr, fnu, enu, c, half)
        if not np.isfinite(fm) or fm <= 0 or not em > 0 or fm / em < MIN_SNR:
            continue
        rows.append({"sn": sn, "survey": "HST", "filter": name, "mjd": mjd, "phase": phase,
                     "phase_src": phase_src, "m_ab": -2.5 * np.log10(fm) - 48.6,
                     "err": 2.5 / np.log(10) * em / fm, "is_limit": False, "lim_ab": np.nan,
                     "lam_eff": c * (1 + z), "lam_rest": c, "z": z, "ebv_mw": ebv_mw})
    return pd.DataFrame(rows)


def build(raw=RAW, objects_csv=os.path.join(ZEXT, "objects.csv")):
    obj = pd.read_csv(objects_csv, dtype={"sn": str}).drop_duplicates("sn").set_index("sn")
    out = []
    for sn, fn, mjd, z, ebv, r8, bmax in VISITS:
        if r8 is not None and r8 in obj.index:
            o = obj.loc[r8]
            phase, src = (mjd - float(o["t0_mjd"])) / (1 + z) - float(o["t_peak_bol"]), "r8"
        else:
            phase, src = (mjd - bmax) / (1 + z), "bpeak"
        d = points_from_spectrum(os.path.join(raw, fn), sn, z, ebv, mjd, phase, src)
        d["r8_name"] = r8 if (r8 is not None and r8 in obj.index) else ""
        d["note"], d["peculiar"] = "HST " + os.path.basename(fn), False
        out.append(d)
    return pd.concat(out, ignore_index=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "icbl_uv_data_hst.csv"))
    a = ap.parse_args(argv)
    d = build()
    d.to_csv(a.out, index=False, float_format="%.5g")
    print(d.groupby(["sn", "mjd"]).agg(n=("filter", "size"), fase=("phase", "first"),
                                       filtros=("filter", lambda s: " ".join(s))).to_string())


if __name__ == "__main__":
    main()
