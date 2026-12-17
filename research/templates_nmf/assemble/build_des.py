"""Lector de DES-SN5YR (tarea A2 del plan frolicking-ember, 2026-12-17).

Lee el par SNANA FITS HEAD/PHOT de la liberación (des-science/DES-SN5YR, 0_DATA/DES-SN5YR_DES) para
los SNID de `catalog/des/des_cc_spec.csv` y escribe, con la convención de assemble/out/:
- sample.csv: sn, snid, ra, dec, z_helio, z_src, type_spec, mwebv, mjd_peak_r;
- photometry.csv: sn, band (desg/desr/desi/desz), mjd, phase_obs, field, flux, flux_err, mag_ab,
  mag_err, is_limit, a_mw, mag_ab_mwcorr.

Convenciones:
- mag = 27.5 − 2.5 log10(FLUXCAL); FLUXCAL ≤ 0 queda como límite (mag NaN, is_limit True).
- A_b = R_b · MWEBV con R de DECam (Schlafly & Finkbeiner 2011, R_V = 3.1).
- Se descartan épocas con PHOTFLAG & 1016 ≠ 0 (máscara de rechazo de DES-SN).
- phase_obs = MJD − MJD del máximo FLUXCAL en r (marco del observador; des_colors la pasa a reposo).
- z_src = host_specz si HOSTGAL_SPECZ > 0; si no, el z de la liberación queda marcado `other`.

Uso (en el cluster):
    python assemble/build_des.py --names catalog/des/des_cc_spec.csv \
        --head catalog/objects/raw/des_sn5yr/DES-SN5YR_DES_HEAD.FITS.gz \
        --phot catalog/objects/raw/des_sn5yr/DES-SN5YR_DES_PHOT.FITS.gz --out assemble/out/des
    python assemble/build_des.py --names catalog/des/des_cc_spec.csv \
        --check-training 'nmf/out/**/objects.csv' 'nmf/out/classes/*/*/*/objects.csv' 'nmf/out/classes/*/*/*/*/objects.csv'
"""
import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

R_DECAM = {"g": 3.237, "r": 2.176, "i": 1.595, "z": 1.217}
PHOTFLAG_REJECT = 1016
ZP = 27.5


def _s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def snid_from_ref(ref):
    m = re.search(r"SNID=(\d+)", str(ref))
    return m.group(1) if m else None


def read_des(head_path, phot_path, snids, reject_mask=PHOTFLAG_REJECT):
    """(sample, photometry) de los SNID pedidos."""
    from astropy.io import fits
    h = fits.open(head_path)[1].data
    p = fits.open(phot_path)[1].data
    hid = np.array([_s(x).strip() for x in h["SNID"]])
    want = [str(s) for s in snids]
    srows, prows = [], []
    for k in np.flatnonzero(np.isin(hid, want)):
        q = p[int(h["PTROBS_MIN"][k]) - 1:int(h["PTROBS_MAX"][k])]
        band = np.array([_s(x).strip() for x in q["BAND"]])
        ok = (band != "-") & ((np.asarray(q["PHOTFLAG"]) & reject_mask) == 0)
        band, mjd = band[ok], np.asarray(q["MJD"], float)[ok]
        flux, ferr = np.asarray(q["FLUXCAL"], float)[ok], np.asarray(q["FLUXCALERR"], float)[ok]
        field = np.array([_s(x).strip() for x in q["FIELD"]])[ok]
        r = band == "r"
        t0 = float(mjd[r][np.argmax(flux[r])]) if r.any() else np.nan
        ebv = float(h["MWEBV"][k])
        specz = float(h["HOSTGAL_SPECZ"][k]) if "HOSTGAL_SPECZ" in h.columns.names else -9.0
        snid = hid[k]
        srows.append({"snid": snid, "ra": float(h["RA"][k]), "dec": float(h["DEC"][k]),
                      "z_helio": float(h["REDSHIFT_HELIO"][k]),
                      "z_src": "host_specz" if specz > 0 else "other", "mwebv": ebv,
                      "mjd_peak_r": t0})
        pos = flux > 0
        safe = np.where(pos, flux, 1.0)
        mag = np.where(pos, ZP - 2.5 * np.log10(safe), np.nan)
        merr = np.where(pos, 2.5 / np.log(10) * ferr / safe, np.nan)
        a_mw = np.array([R_DECAM.get(bb, np.nan) * ebv for bb in band])
        prows.append(pd.DataFrame({
            "snid": snid, "band": ["des" + bb for bb in band], "mjd": mjd, "phase_obs": mjd - t0,
            "field": field, "flux": flux, "flux_err": ferr, "mag_ab": mag, "mag_err": merr,
            "is_limit": ~pos, "a_mw": a_mw, "mag_ab_mwcorr": mag - a_mw}))
    phot = pd.concat(prows, ignore_index=True) if prows else pd.DataFrame()
    return pd.DataFrame(srows), phot


def training_overlap(names, objects_csvs):
    """Nombres de DES que aparecen en algún objects.csv de entrenamiento (debe ser vacío)."""
    seen = set()
    for f in objects_csvs:
        o = pd.read_csv(f, dtype=str)
        col = "sn" if "sn" in o.columns else o.columns[0]
        seen |= set(o[col].dropna())
    return set(names) & seen


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--names", required=True, help="catalog/des/des_cc_spec.csv")
    ap.add_argument("--head")
    ap.add_argument("--phot")
    ap.add_argument("--out")
    ap.add_argument("--check-training", nargs="+", metavar="OBJECTS_CSV",
                    help="sale con 1 si algún nombre de --names aparece en estos objects.csv")
    a = ap.parse_args(argv)
    names = pd.read_csv(a.names, dtype=str)
    if a.check_training:
        files = [f for g in a.check_training for f in glob.glob(g)]
        over = training_overlap(names["name"], files)
        print(f"{len(files)} objects.csv revisados; en entrenamiento: {sorted(over) or 'ninguno'}")
        raise SystemExit(1 if over else 0)
    names["snid"] = names["ref"].map(snid_from_ref)
    s, ph = read_des(a.head, a.phot, names["snid"].dropna())
    meta = names.dropna(subset=["snid"]).set_index("snid")[["name", "type_spec"]]
    s = s.join(meta, on="snid").rename(columns={"name": "sn"})
    ph = ph.join(meta["name"], on="snid").rename(columns={"name": "sn"})
    os.makedirs(a.out, exist_ok=True)
    s[["sn", "snid", "ra", "dec", "z_helio", "z_src", "type_spec", "mwebv", "mjd_peak_r"]].to_csv(
        os.path.join(a.out, "sample.csv"), index=False)
    ph.drop(columns="snid").to_csv(os.path.join(a.out, "photometry.csv"), index=False)
    print(f"ok {len(s)} SN, {len(ph)} épocas -> {a.out}")


if __name__ == "__main__":
    main()
