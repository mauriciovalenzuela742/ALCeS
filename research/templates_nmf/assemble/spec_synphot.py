"""Fotometría sintética desde espectros (caso A del NMF de curvas de luz).

Uso:
    python spec_synphot.py [--floor-mag 0.1]

Decisión del profesor (2026-11-12): un objeto sirve para los templates con fotometría O espectros.
Como el NMF es sobre curvas de luz, en el caso A los espectros entran al GP como puntos de
fotometría sintética en las mismas bandas que la fotometría de CSP-I (uBgVri). Así entran también
las SNII de Gutiérrez+17 que no tienen fotometría publicada en Anderson+24.

Por qué las mismas bandas: gpimg admite como máximo 6 longitudes de onda por curva de luz
(`GPIMG_MAXB`), y uBgVri ya son 6. Un espectro integrado en bandas nuevas no cabría.

Cómo se integra:
- Filtros top-hat aproximados (`TOPHAT`, en Å, sistema del observador). No son las curvas reales de
  CSP: la incertidumbre de la calibración en flujo de los espectros (el piso) domina igual.
- f_nu promedio en la banda (detector que cuenta fotones):
  <f_nu> = ∫ f_λ λ dλ / ∫ (c/λ) dλ.
- Solo bandas cubiertas por completo por el espectro y con flujo positivo.
- Corrección por la Vía Láctea con la misma ley que la fotometría (`mw_extinction.a_lambda`),
  evaluada en el centro de la banda.
- Error: un piso de calibración `floor_mag` (0.1 mag por defecto), sin ruido del espectro.
- Recalibración gris (desde 2026-11-14, `spec_recal.py`): cada espectro se escala a la fotometría
  de CSP-I de su época (mediana de f_fot/f_sint en las bandas con fotometría a ≤ `--max-gap` días,
  8 por defecto: el plateau es suave y la cadencia de CSP-I es de varios días)
  y se descartan los puntos sintéticos en bandas con fotometría a ≤ `--gap-keep` días. Con el
  flujo absoluto de los espectros, el caso A daba un χ²/punto mediano de 22–53 en la validación
  contra la fotometría. `--no-recal` vuelve al comportamiento anterior.
- Si dos archivos de la misma noche (brazo azul y rojo) cubren la misma banda, se promedian.
- Unidades: se aceptan los FITS con BUNIT de flujo (erg/cm2/s/A). Los que no declaran BUNIT (o
  traen un valor ilegible) se usan suponiendo f_λ y quedan marcados (`bunit_assumed`). COUNTS y
  DU/PIXEL se descartan.

Escribe `out/csp_snii/synphot.csv` con las columnas que usa `nmf/run_grid.py`.
"""
import argparse
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "catalog", "objects", "scripts"))
from mw_extinction import a_lambda  # noqa: E402
from spec_recal import recalibrate_table  # noqa: E402

C_AA = 2.99792458e18  # Å/s
UJY = 1e-29

# Bandas top-hat (Å, observador), aproximadas al ancho de los filtros de la Swope (CSP-I).
TOPHAT = {
    "u": (3250.0, 3950.0),
    "B": (3900.0, 4900.0),
    "g": (4000.0, 5450.0),
    "V": (4950.0, 5850.0),
    "r": (5500.0, 6900.0),
    "i": (6900.0, 8400.0),
}
BAD_UNITS = ("COUNTS", "DU/PIXEL")


def band_fnu(wave, flam, lo, hi):
    """<f_nu> [erg/s/cm2/Hz] en un top-hat [lo, hi]; NaN si el espectro no cubre la banda."""
    ok = np.isfinite(wave) & np.isfinite(flam)
    wave, flam = wave[ok], flam[ok]
    if wave.size < 3 or wave.min() > lo or wave.max() < hi:
        return math.nan
    sel = (wave >= lo) & (wave <= hi)
    if sel.sum() < 3:
        return math.nan
    w, f = wave[sel], flam[sel]
    num = np.trapezoid(f * w, w)
    den = np.trapezoid(C_AA / w, w)
    return num / den


def read_spectrum(path):
    """(λ [Å], f_λ, bunit) de un FITS 1D con solución lineal (CRVAL1, CDELT1/CD1_1, CRPIX1).
    Si la imagen es multiespectro (formato IRAF), se usa la primera fila."""
    import warnings

    from astropy.io import fits

    with warnings.catch_warnings():
        # Cabeceras antiguas de ESO con tarjetas no estándar: no afectan a λ ni al flujo.
        warnings.simplefilter("ignore")
        with fits.open(path) as h:
            hd = h[0].header
            data = np.asarray(h[0].data, dtype=float)
    while data.ndim > 1:
        data = data[0]
    w0, p0 = hd.get("CRVAL1"), hd.get("CRPIX1", 1.0)
    dw = hd.get("CDELT1") or hd.get("CD1_1")
    if w0 is None or not dw:
        return None, None, hd.get("BUNIT", "")
    wave = w0 + (np.arange(data.size) + 1 - p0) * dw
    return wave, data, str(hd.get("BUNIT", "") or "")


def unit_status(bunit):
    """'ok', 'assumed' o 'bad'."""
    b = str(bunit).strip()
    if any(x in b.upper() for x in BAD_UNITS):
        return "bad"
    if "erg" in b.lower():
        return "ok"
    return "assumed"


def synphot_rows(index, sample, base, floor_mag=0.1, lam_eff=None):
    """Una fila por (SN, noche, banda)."""
    lam_eff = lam_eff or {b: 0.5 * (lo + hi) for b, (lo, hi) in TOPHAT.items()}
    ebv = sample.set_index("sn")["ebv_mw"].to_dict()
    rows = []
    for _, s in index.dropna(subset=["sn"]).iterrows():
        st = unit_status(s.get("bunit", ""))
        if st == "bad":
            continue
        wave, flam, _ = read_spectrum(os.path.join(base, s["file"]))
        if wave is None:
            continue
        for b, (lo, hi) in TOPHAT.items():
            fnu = band_fnu(wave, flam, lo, hi)
            if not (np.isfinite(fnu) and fnu > 0):
                continue
            e = ebv.get(s["sn"], math.nan)
            corr = 10 ** (0.4 * a_lambda(0.5 * (lo + hi), e)) if np.isfinite(e) else 1.0
            f = fnu * corr / UJY
            rows.append({"sn": s["sn"], "mjd": float(s["mjd"]), "band": b,
                         "lambda_eff": lam_eff[b], "fnu_ujy": f,
                         "fnu_err_ujy": f * floor_mag * math.log(10) / 2.5,
                         "origin": "spec", "file": s["file"], "bunit_assumed": st == "assumed",
                         "mw_corrected": bool(np.isfinite(e))})
    d = pd.DataFrame(rows)
    if d.empty:
        return d
    # Misma noche, misma banda (dos brazos o espectros repetidos): promedio.
    d["night"] = np.floor(d["mjd"] + 0.5).astype(int)
    agg = d.groupby(["sn", "night", "band"], as_index=False).agg(
        mjd=("mjd", "mean"), lambda_eff=("lambda_eff", "first"), fnu_ujy=("fnu_ujy", "mean"),
        fnu_err_ujy=("fnu_err_ujy", "mean"), origin=("origin", "first"),
        file=("file", lambda x: ";".join(sorted(set(x)))),
        bunit_assumed=("bunit_assumed", "any"), mw_corrected=("mw_corrected", "all"))
    return agg.drop(columns="night")


def main(argv=None):
    from _common import RAW

    ap = argparse.ArgumentParser()
    ap.add_argument("--floor-mag", type=float, default=0.1)
    ap.add_argument("--max-gap", type=float, default=8.0)
    ap.add_argument("--gap-keep", type=float, default=2.0)
    ap.add_argument("--no-recal", action="store_true",
                    help="flujo absoluto de los espectros, sin escalar a la fotometría")
    ap.add_argument("--out", default=os.path.join(HERE, "out", "csp_snii", "synphot.csv"))
    args = ap.parse_args(argv)

    csp = os.path.join(HERE, "out", "csp_snii")
    index = pd.read_csv(os.path.join(csp, "spectra.csv"), dtype={"sn": str})
    sample = pd.read_csv(os.path.join(csp, "sample.csv"), dtype={"sn": str})
    phot = pd.read_csv(os.path.join(csp, "photometry.csv"), dtype={"sn": str})
    # λ_eff de cada banda: la mediana de la fotometría real de CSP-I, para que el GP use la misma
    # longitud de onda en puntos fotométricos y sintéticos.
    lam = phot.dropna(subset=["lambda_eff"]).groupby("band")["lambda_eff"].median().to_dict()
    lam = {b: lam.get(b, 0.5 * (lo + hi)) for b, (lo, hi) in TOPHAT.items()}
    base = os.path.join(RAW, "csp_snii_spectra_gutierrez17")
    d = synphot_rows(index, sample, base, args.floor_mag, lam)
    n_raw = len(d)
    if not args.no_recal:
        # Escala gris de cada espectro contra la fotometría de CSP-I (`spec_recal.py`). Los
        # espectros de SN sin fotometría cercana se conservan sin recalibrar (recal=False): son
        # los que el caso A suma (SN con solo espectros).
        good = phot[phot["in_sample"] & phot["fnu_ujy"].notna()]
        d = recalibrate_table(d, good, args.max_gap, args.gap_keep, args.floor_mag,
                              keep_unanchored=True)
    d.to_csv(args.out, index=False, float_format="%.6g")
    has_phot = set(phot[phot["in_sample"] & phot["fnu_ujy"].notna()]["sn"])
    only = d[~d["sn"].isin(has_phot)]
    recal = (f"; recalibrados {int(d['recal'].sum())}, sin ancla {int((~d['recal']).sum())}, "
             f"escala mediana {d.loc[d['recal'], 'scale'].median():.2f}"
             if "recal" in d else "")
    print(f"{len(d)} puntos sintéticos (de {n_raw}) de {d['sn'].nunique()} SNe "
          f"({only['sn'].nunique()} sin fotometría de Anderson+24); "
          f"{int(d['bunit_assumed'].sum())} con BUNIT supuesto{recal} -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
