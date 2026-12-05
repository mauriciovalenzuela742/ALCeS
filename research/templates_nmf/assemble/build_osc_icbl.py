"""Ic-BL del censo (2026-12-04) con fotometría publicada, desde los JSON del Open Supernova Catalog.

Uso: python build_osc_icbl.py   (necesita la caché catalog/objects/raw/icbl_census/osc/)

Por SN se elige una sola fuente homogénea con errores (`SPEC`): así no se mezclan sistemas ni se
repite el mismo dato. UBVRI (Vega) pasan a AB con Blanton & Roweis (2007); SDSS y GROND ya son AB.
2010bh: sin los primeros 2 d desde GRB 100316D (afterglow y ruptura). 1997ef: solo V de CfA.
2005kr: solo detecciones. Escribe out/osc_icbl/{photometry,sample}.csv.
"""
import json
import math
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from build_csp_sesn import ebv_mw  # noqa: E402
from mw_extinction import a_lambda  # noqa: E402

RAW = os.path.join(HERE, "..", "catalog", "objects", "raw", "icbl_census", "osc")
# banda de OSC: (nombre, λ_eff [Å], AB − sistema)
BANDS = {"U": ("U", 3605, 0.79), "B": ("B", 4353, -0.09), "V": ("V", 5477, 0.02),
         "R": ("R", 6349, 0.21), "R_c": ("R", 6349, 0.21), "I": ("I", 8060, 0.45),
         "g'": ("g'", 4702, 0.0), "r'": ("r'", 6176, 0.0), "i'": ("i'", 7490, 0.0),
         "z'": ("z'", 8947, 0.0), "i": ("i'", 7490, 0.0), "z": ("z'", 8947, 0.0)}
SYS_MAG = 0.03   # sistemático de la conversión Vega a AB
# sn: (ra, dec, z, fuente de OSC, instrumento o None, MJD mínimo, referencia)
SPEC = {"2012ap": (75.05717, -3.34756, 0.0121, "4", None, 0, "Milisavljevic+15"),
        "1997ef": (119.26196, 49.56147, 0.01168, "8,16", None, 0, "Iwamoto+00 (CfA)"),
        "2005kr": (47.12363, 0.88894, 0.1338, "3", None, 0, "Sako+14 (SDSS-II)"),
        "2010bh": (107.6325, -56.25561, 0.0592, "5", None, 55273.5, "Cano+11")}


def main():
    out = os.path.join(HERE, "out", "osc_icbl")
    os.makedirs(out, exist_ok=True)
    smp = pd.DataFrame([{"sn": k, "ra": v[0], "dec": v[1], "z_helio": v[2], "type": "Ic-BL",
                         "ref": v[6]} for k, v in SPEC.items()])
    smp["ebv_mw"] = ebv_mw(smp, os.path.join(out, "ebv_mw_irsa.csv"))
    rows = []
    for s in smp.itertuples():
        _, _, z, src, _, mjd_min, _ = SPEC[s.sn]
        with open(os.path.join(RAW, f"SN{s.sn}.json"), encoding="utf-8") as f:
            phot = next(iter(json.load(f).values()))["photometry"]
        for p in phot:
            if p.get("source") != src or p.get("upperlimit") or "e_magnitude" not in p \
                    or p.get("band") not in BANDS or isinstance(p["time"], list):
                continue
            band, lam, off = BANDS[p["band"]]
            mjd, m = float(p["time"]), float(p["magnitude"]) + off
            if mjd < mjd_min:
                continue
            e = math.hypot(float(p["e_magnitude"]), SYS_MAG if off else 0.0)
            a = a_lambda(float(lam), s.ebv_mw)
            fnu = 10 ** (-0.4 * (m - a - 23.9))
            rows.append({"sn": s.sn, "band": band, "mjd": mjd, "mag_ab": m, "mag_err": e,
                         "lambda_eff": lam, "a_mw": a, "mag_ab_mwcorr": m - a, "fnu_ujy": fnu,
                         "fnu_err_ujy": fnu * e * math.log(10) / 2.5, "lambda_rest": lam / (1 + z),
                         "type": "Ic-BL"})
    ph = pd.DataFrame(rows).sort_values(["sn", "mjd"])
    ph.to_csv(os.path.join(out, "photometry.csv"), index=False, float_format="%.8g")
    smp["n_phot"] = smp["sn"].map(ph.groupby("sn").size())
    smp.to_csv(os.path.join(out, "sample.csv"), index=False, float_format="%.6g")
    print(ph.groupby(["sn", "band"]).size().unstack(fill_value=0).to_string())
    print(smp.to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
