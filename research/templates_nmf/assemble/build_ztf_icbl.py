"""Curvas de luz ZTF de las Ic-BL de ZTF BTS, desde la API pública de ALeRCE.

Uso:
    python build_ztf_icbl.py [--window -30 200] [--refresh]

Por qué: Ic-BL es la clase prioritaria (2026-11-13). El catálogo conoce 96 Ic-BL de ZTF BTS, pero sin
fotometría, así que ninguna llegaba al nivel `modelo` de la viabilidad.

Fuente y limitaciones:
- `https://api.alerce.online/v2/lightcurve/lightcurve/<oid>`: detecciones de las alertas de ZTF
  (imagen diferencia, PSF), sin cuenta. Las magnitudes son AB.
- Son detecciones a ≥5σ: cerca del límite la curva queda sesgada hacia arriba y no hay flujo forzado
  antes de la detección. La fotometría forzada de ALeRCE solo existe desde fines de 2023, y la del
  ZTF Forced Photometry Service (IRSA) pide cuenta. Para la versión publicable conviene reemplazar
  estas curvas por fotometría forzada (ver README).
- Solo g y r (el programa público de ZTF; i es privado). El GP tiene entonces dos longitudes de onda;
  la estructura en λ debe venir de espectros (caso A).
- Se usan solo detecciones con `isdiffpos=1` (flujo positivo sobre la referencia) y no `dubious`.
- Ventana en días del observador alrededor de la primera detección (`--window`), para no mezclar
  detecciones de años posteriores (nuevos transientes en el host o residuos de la resta).
- E(B-V)_MW de IRSA (Schlafly & Finkbeiner 2011), con la misma caché que `build_csp_sesn.py`.

Escribe `out/ztf_icbl/{photometry,sample}.csv` con las columnas de las otras muestras.
"""
import argparse
import json
import math
import os
import sys
import time
import urllib.request

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "catalog", "objects", "scripts"))
from _common import RAW  # noqa: E402
from build_csp_sesn import ebv_mw  # noqa: E402
from mw_extinction import a_lambda  # noqa: E402

API = "https://api.alerce.online/v2/lightcurve/lightcurve/{oid}"
API_MS = "https://api-lsst.alerce.online/lightcurve_api/lightcurve?oid={oid}&survey_id=ztf"
BANDS = {1: ("ztfg", 4746.5), 2: ("ztfr", 6366.4), 3: ("ztfi", 7829.0)}  # λ_eff (Å), SVO
PARTS = os.path.join(HERE, "..", "catalog", "objects", "parts", "ztf_bts.csv")
HOST_Z = os.path.join(HERE, "ztf_icbl_host_z.csv")
EXTRA = os.path.join(HERE, "ztf_icbl_extra.csv")  # Ic-BL del censo fuera de BTS (2026-12-04)


def fetch_lc(oid, cache, refresh=False):
    path = os.path.join(cache, f"{oid}.json")
    if refresh or not os.path.exists(path):
        req = urllib.request.Request(API.format(oid=oid), headers={"User-Agent": "templates-nmf"})
        with urllib.request.urlopen(req, timeout=120) as f:
            data = f.read()
        with open(path, "wb") as f:
            f.write(data)
        time.sleep(0.3)
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def use_multisurvey_dubious(oid, cache):
    """Cambia `dubious` del JSON en caché por el de la API multisurvey (la API v2 marca dudosas todas
    las detecciones r, i de SN 2026abvq y la multisurvey no; las magnitudes son las mismas). Se
    aplica solo a las SN de `EXTRA`, para no mover la muestra anterior."""
    path = os.path.join(cache, f"{oid}.json")
    with open(path, encoding="utf-8") as f:
        lc = json.load(f)
    if lc.get("dubious_source") != "multisurvey":
        req = urllib.request.Request(API_MS.format(oid=oid), headers={"User-Agent": "templates-nmf"})
        with urllib.request.urlopen(req, timeout=120) as f:
            ms = {round(x["mjd"], 4): x["dubious"] for x in json.load(f)["detections"]}
        for x in lc["detections"]:
            x["dubious"] = ms.get(round(x["mjd"], 4), x["dubious"])
        lc["dubious_source"] = "multisurvey"
        with open(path, "w", encoding="utf-8") as f:
            json.dump(lc, f)
    return lc


def detections(lc, window):
    """Detecciones útiles dentro de la ventana; DataFrame (mjd, fid, mag, e_mag)."""
    d = pd.DataFrame(lc.get("detections", []))
    if d.empty:
        return d
    d = d[(d["isdiffpos"] == 1) & (~d["dubious"].astype(bool)) & d["fid"].isin(BANDS)]
    d = d.dropna(subset=["mag", "e_mag"])
    if d.empty:
        return d
    t0 = d["mjd"].min()
    d = d[(d["mjd"] >= t0 + window[0]) & (d["mjd"] <= t0 + window[1])]
    return d[["mjd", "fid", "mag", "e_mag"]].sort_values("mjd")


def alerce_position(lc):
    """Posición mediana (ra, dec, n) de las detecciones positivas y no dudosas de ALeRCE; con todas
    las detecciones si no queda ninguna. Las de `ztf_bts.csv` vienen redondeadas a 3 decimales
    (hasta ~1.8″ de desfase), y la fotometría forzada pedida ahí pierde flujo (2026-12-05)."""
    d = pd.DataFrame(lc.get("detections", []))
    if d.empty or not {"ra", "dec"} <= set(d.columns):
        return np.nan, np.nan, 0
    g = d[(d["isdiffpos"] == 1) & (~d["dubious"].astype(bool))].dropna(subset=["ra", "dec"])
    g = g if len(g) else d.dropna(subset=["ra", "dec"])
    return float(np.median(g["ra"])), float(np.median(g["dec"])), len(g)


def to_rows(sn, z, ebv, det):
    rows = []
    for r in det.itertuples():
        band, lam = BANDS[int(r.fid)]
        amw = a_lambda(lam, ebv) if np.isfinite(ebv) else 0.0
        m = r.mag - amw
        f = 10 ** (-0.4 * (m - 23.9))  # µJy (AB)
        rows.append({"sn": sn, "band": band, "mjd": r.mjd, "mag_ab": r.mag, "mag_err": r.e_mag,
                     "lambda_eff": lam, "a_mw": amw, "mag_ab_mwcorr": m, "fnu_ujy": f,
                     "fnu_err_ujy": f * r.e_mag * math.log(10) / 2.5,
                     "lambda_rest": lam / (1 + z), "type": "Ic-BL"})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--window", type=float, nargs=2, default=(-30.0, 200.0))
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "out", "ztf_icbl"))
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    cache = os.path.join(RAW, "ztf_bts_alerce")
    os.makedirs(cache, exist_ok=True)

    bts = pd.read_csv(PARTS, dtype=str)
    bts = bts[bts["subclass"] == "Ic-BL"].copy()
    sample = pd.DataFrame({"sn": bts["sn_name"], "iau": bts["alt_names"],
                           "ra": bts["ra"].astype(float), "dec": bts["dec"].astype(float),
                           "z_helio": pd.to_numeric(bts["z"], errors="coerce"), "type": "Ic-BL"})
    ex = pd.read_csv(EXTRA, dtype={"sn": str})
    ex = ex.rename(columns={"z": "z_helio"})[["sn", "iau", "ra", "dec", "z_helio"]]
    sample = pd.concat([sample, ex.assign(type="Ic-BL")], ignore_index=True)
    # z del host (NED o líneas en la literatura) donde BTS da z de dos decimales (ajuste al espectro de la SN, error ~0.01):
    # `check_host_z.py`, revisado a mano el 2026-12-02 (`ztf_icbl_host_z.csv`).
    host = pd.read_csv(HOST_Z, dtype={"sn": str}).set_index("sn")["z_host"]
    sample["z_source"] = np.where(sample["sn"].isin(host.index), "host", "bts")
    sample.loc[sample["sn"].isin(ex["sn"]), "z_source"] = "host"
    sample["z_helio"] = sample["sn"].map(host).fillna(sample["z_helio"])
    sample["ebv_mw"] = ebv_mw(sample, os.path.join(args.out, "ebv_mw_irsa.csv"))

    rows, fails, pos = [], [], {}
    for s in sample.itertuples():
        try:
            lc = fetch_lc(s.sn, cache, args.refresh)
            if s.sn in set(ex["sn"]):
                lc = use_multisurvey_dubious(s.sn, cache)
            det = detections(lc, args.window)
        except Exception as e:  # noqa: BLE001 - se registra y se sigue con el resto
            fails.append((s.sn, str(e)))
            continue
        pos[s.sn] = alerce_position(lc)
        if not det.empty and np.isfinite(s.z_helio):
            rows += to_rows(s.sn, s.z_helio, s.ebv_mw, det)
    phot = pd.DataFrame(rows)
    # %.10g: con %.6g el MJD quedaba en 0.1 d y ra/dec en 3 decimales.
    phot.to_csv(os.path.join(args.out, "photometry.csv"), index=False, float_format="%.10g")

    g = phot.groupby("sn")
    sample = sample.set_index("sn")
    # Posición: mediana de ALeRCE (la de BTS/censo queda en ra_cat, dec_cat; sep_cat en ″).
    p = pd.DataFrame.from_dict(pos, orient="index", columns=["ra_alerce", "dec_alerce", "n_pos"])
    sample["ra_cat"], sample["dec_cat"] = sample["ra"], sample["dec"]
    has = p.index[p["n_pos"] > 0]
    sample.loc[has, "ra"] = p.loc[has, "ra_alerce"]
    sample.loc[has, "dec"] = p.loc[has, "dec_alerce"]
    sample["sep_cat"] = 3600 * np.hypot((sample["ra"] - sample["ra_cat"])
                                        * np.cos(np.radians(sample["dec"])),
                                        sample["dec"] - sample["dec_cat"])
    sample["n_phot"] = g.size()
    sample["bands"] = g["band"].agg(lambda b: ";".join(sorted(set(b))))
    sample["n_nights"] = g["mjd"].agg(lambda m: np.unique(np.floor(m + 0.5)).size)
    sample["first_det_mjd"] = g["mjd"].min()
    r = phot[phot["band"] == "ztfr"]
    sample["mjd_peak_r"] = r.loc[r.groupby("sn")["fnu_ujy"].idxmax()].set_index("sn")["mjd"]
    sample["rise_d"] = sample["mjd_peak_r"] - sample["first_det_mjd"]
    sample.reset_index().to_csv(os.path.join(args.out, "sample.csv"), index=False,
                                float_format="%.10g")
    ok = sample["n_phot"].fillna(0) >= 15
    print(f"{len(sample)} Ic-BL; {int(sample['n_phot'].notna().sum())} con detecciones; "
          f"{int(ok.sum())} con ≥15 puntos; {int((ok & (sample['rise_d'] > 0)).sum())} con subida "
          f"en r antes del máximo; fallas de descarga: {len(fails)} -> {args.out}")
    for sn, e in fails:
        print(f"  falla {sn}: {e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
