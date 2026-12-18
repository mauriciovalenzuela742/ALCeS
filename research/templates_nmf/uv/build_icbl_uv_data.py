"""Catálogo de datos UV de Ic-BL (tarea A1 del plan UV, 2026-12-18).

Junta en `uv/icbl_uv_data.csv` la fotometría de las Ic-BL con datos bajo 3300 Å en reposo:
- Swift/UVOT de SOUSA (Brown+14), magnitudes Vega → AB (Breeveld+11), corregidas por la Vía Láctea
  (CCM89+O'Donnell94, `assemble/mw_extinction.a_lambda`); sin detección queda la cota 3σ (`lim_ab`);
- SDSS-II u′g′r′ de SN 2005kr (OSC), como en Z1 (`paper/icbl_nmf/results/zext/uv_calib.py`).
Los espectros UV de HST (2002ap, 2014ad; `catalog/objects/raw/hst_uv_icbl/`) se agregan aparte.

Fases en reposo: para los objetos de la muestra r8, desde el máximo pseudobolométrico de su template
((MJD − t0)/(1+z) − t_peak_bol, `zext/data/objects.csv`); para el resto, desde el máximo en V de la
curva SOUSA (`phase_src = vpeak`, que puede caer 1–2 d después del bolométrico).

La extinción del huésped NO se corrige aquí: `nmf/uv_calib.py` usa un residuo sin enrojecimiento
(UV − V corregido con B − V), que la cancela para R_V ≈ 3.1.

Uso (local):  python uv/build_icbl_uv_data.py --out uv/icbl_uv_data.csv
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TNMF = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(TNMF, "assemble"))
from mw_extinction import a_lambda  # noqa: E402

RAW = os.path.join(TNMF, "catalog", "objects", "raw", "swift_sousa")
ZEXT = os.path.join(TNMF, "..", "..", "paper", "icbl_nmf", "results", "zext", "data")
LEFF = {"UVW2": 2084.0, "UVM2": 2246.0, "UVW1": 2600.0, "U": 3465.0, "B": 4392.0, "V": 5468.0,
        "u'": 3551.0, "g'": 4686.0, "r'": 6166.0}
AB_MINUS_VEGA = {"UVW2": 1.73, "UVM2": 1.69, "UVW1": 1.51, "U": 1.02, "B": -0.13, "V": -0.01}

# sn, archivo SOUSA, z, E(B−V)_MW, nombre en r8 (o None), nota. z y A_V de las listas SOUSA
# (E = A_V/3.1) salvo 2018gep y 2020adow (BTS); ver uv/icbl_uv_inventory.md.
CONFIG = [
    ("2006aj", "SN2006aj_uvotB15.1.dat", 0.033, 0.391 / 3.1, "2006aj", "GRB 060218; antes de −5 d domina el enfriamiento"),
    ("2016coi", "SN2016coi_uvotB15.1.dat", 0.003646, 0.228 / 3.1, None, ""),
    ("2018gep", "SN2018gep_uvotB15.1.dat", 0.032, 0.0092, "ZTF18abukavn", "rápida y luminosa"),
    ("2020adow", "SN2020adow_uvotB20.0.dat", 0.0075, 0.031, None, "BTS la tipifica Ic; Ic-BL en Srinivasaragavan+24"),
    ("2012ap", "SN2012ap_uvotB15.1.dat", 0.012115, 0.137 / 3.1, "2012ap", "solo UVW1"),
    ("2007D", "SN2007D_uvotB15.1.dat", 0.023146, 0.899 / 3.1, "2007D", "muy enrojecida"),
    ("2007bg", "SN2007bg_uvotB15.1.dat", 0.034, 0.056 / 3.1, None, "1 época"),
    ("PTF10qts", "PTF10qts_uvotB15.1.dat.nosub", 0.0907, 0.078 / 3.1, "PTF10qts", "sin restar el huésped"),
    ("2009bb", "SN2009bb_uvotB15.1.dat", 0.009877, 0.263 / 3.1, None, "solo cotas UV"),
    ("PTF11qcj", "PTF11qcj_uvotB15.1.dat", 0.0287, 0.029 / 3.1, None, "solo cotas UV"),
]
PECULIAR = {"2006aj", "2018gep"}
MIN_PHASE = {"2006aj": -5.0}
EBV_2005KR = 0.0854


def read_sousa_full(path):
    """filter, mjd, mag (NaN sin detección), err, lim (cota 3σ), is_limit — magnitudes Vega."""
    rows = []
    for ln in open(path, encoding="utf-8", errors="replace"):
        p = ln.split()
        if not p or ln.lstrip().startswith("#") or len(p) < 5:
            continue
        try:
            mag = np.nan if p[2] == "NULL" else float(p[2])
            err = np.nan if p[3] == "NULL" else float(p[3])
            lim = np.nan if p[4] == "NULL" else float(p[4])
            rows.append((p[0], float(p[1]), mag, err, lim))
        except ValueError:
            continue
    d = pd.DataFrame(rows, columns=["filter", "mjd", "mag", "err", "lim"])
    d["is_limit"] = d["mag"].isna() & d["lim"].notna()
    return d[d["mag"].notna() | d["is_limit"]].reset_index(drop=True)


def _phase(mjd, z, phase_ref, vpeak_mjd):
    kind, obj = phase_ref
    if kind == "r8":
        return (np.asarray(mjd) - float(obj["t0_mjd"])) / (1 + z) - float(obj["t_peak_bol"])
    return (np.asarray(mjd) - vpeak_mjd) / (1 + z)


def points_from_sousa(path, sn, z, ebv_mw, phase_ref):
    """Puntos AB corregidos por la Vía Láctea, con fase en reposo y λ en reposo."""
    d = read_sousa_full(path)
    d = d[d["filter"].isin(AB_MINUS_VEGA)].copy()
    v = d[(d["filter"] == "V") & (~d["is_limit"])]
    vpeak = float(v.loc[v["mag"].idxmin(), "mjd"]) if len(v) else np.nan
    lam = d["filter"].map(LEFF).to_numpy(float)
    a = a_lambda(lam, ebv_mw)
    off = d["filter"].map(AB_MINUS_VEGA).to_numpy(float)
    d["m_ab"] = d["mag"] + off - a
    d["lim_ab"] = np.where(d["is_limit"], d["lim"] + off - a, np.nan)
    d["lam_eff"], d["lam_rest"] = lam, lam / (1 + z)
    d["phase"] = _phase(d["mjd"], z, phase_ref, vpeak)
    d["phase_src"] = phase_ref[0]
    d["sn"], d["z"], d["ebv_mw"], d["survey"] = sn, z, ebv_mw, "Swift"
    return d[["sn", "survey", "filter", "mjd", "phase", "phase_src", "m_ab", "err", "is_limit", "lim_ab",
              "lam_eff", "lam_rest", "z", "ebv_mw"]].reset_index(drop=True)


def points_2005kr(path, obj):
    """u′g′r′ de SDSS-II (OSC), AB, corregidos por la Vía Láctea; fase desde el template r8."""
    z = float(obj["z"])
    o = list(json.load(open(path, encoding="utf-8")).values())[0]
    rows = []
    for p in o["photometry"]:
        b = p.get("band")
        if b in ("u'", "g'", "r'") and not p.get("upperlimit", False) and "e_magnitude" in p:
            lam = LEFF[b]
            rows.append({"sn": "2005kr", "survey": "SDSS", "filter": b, "mjd": float(p["time"]),
                         "m_ab": float(p["magnitude"]) - float(a_lambda(np.array([lam]), EBV_2005KR)[0]),
                         "err": float(p["e_magnitude"]), "is_limit": False, "lim_ab": np.nan,
                         "lam_eff": lam, "lam_rest": lam / (1 + z), "z": z, "ebv_mw": EBV_2005KR})
    d = pd.DataFrame(rows)
    d["phase"] = _phase(d["mjd"], z, ("r8", obj), np.nan)
    d["phase_src"] = "r8"
    return d


def build(objects_csv=os.path.join(ZEXT, "objects.csv"), raw=RAW, kr_json=os.path.join(ZEXT, "SN2005kr.json")):
    obj = pd.read_csv(objects_csv, dtype={"sn": str}).drop_duplicates("sn").set_index("sn")
    out = []
    for sn, fn, z, ebv, r8, note in CONFIG:
        path = os.path.join(raw, fn)
        if not os.path.exists(path):
            print(f"falta {fn}", file=sys.stderr)
            continue
        ref = ("r8", obj.loc[r8]) if r8 in obj.index else ("vpeak", None)
        d = points_from_sousa(path, sn, z, ebv, ref)
        d["r8_name"], d["note"] = (r8 if r8 in obj.index else ""), note
        out.append(d)
    if os.path.exists(kr_json) and "2005kr" in obj.index:
        d = points_2005kr(kr_json, obj.loc["2005kr"])
        d["r8_name"], d["note"] = "2005kr", "SDSS-II; u′ retenida (no entró al modelo)"
        out.append(d)
    d = pd.concat(out, ignore_index=True)
    d["peculiar"] = d["sn"].isin(PECULIAR)
    keep = np.ones(len(d), bool)
    for sn, p0 in MIN_PHASE.items():
        keep &= ~((d["sn"] == sn) & (d["phase"] < p0))
    return d[keep].reset_index(drop=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "icbl_uv_data.csv"))
    a = ap.parse_args(argv)
    d = build()
    d.to_csv(a.out, index=False, float_format="%.5g")
    uv = d[d["lam_rest"] < 3300]
    s = uv.groupby("sn").agg(n_det=("is_limit", lambda x: int((~x).sum())), n_lim=("is_limit", "sum"),
                             fase_min=("phase", "min"), fase_max=("phase", "max"))
    print(f"{a.out}: {len(d)} puntos; bajo 3300 Å en reposo:\n{s.to_string()}")


if __name__ == "__main__":
    main()
