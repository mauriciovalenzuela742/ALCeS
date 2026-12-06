"""Espectros de Ic-BL de WISeREP como fotometría sintética recalibrada (caso A de la clase icbl).

Uso:
    WISEREP_API_KEY=... python build_wiserep_icbl.py [--max-gap 3] [--floor-mag 0.1] [--refresh]

La API key es personal (WISeREP, "My Account"): solo por variable de entorno, nunca en el repo.

Pasos:
1. Metadatos de todos los espectros públicos con tipo "SN Ic-BL" (`type[]=7`), en JSON
   (`/search/spectra?...&format=json`; 250 por página). Caché en `raw/wiserep_icbl/meta/`.
2. Cruce con las Ic-BL de la clase `icbl` (ZTF BTS, (i)PTF de Taddia+19, CSP-I y CfA) por nombre
   IAU o interno (ZTF…, PTF…). Solo espectros del objeto (no del host).
3. Archivos ASCII de los espectros cruzados (la misma búsqueda con `files_type=ascii` devuelve un
   zip con los archivos). Caché en `raw/wiserep_icbl/files/`.
4. Fotometría sintética con filtros top-hat (como `spec_synphot.py`), con el espectro corregido por
   la Vía Láctea:
   - en las bandas fotométricas del objeto, para anclar la escala;
   - en bandas nuevas (`EXTRA`: U, i, z) donde el objeto no tiene fotometría a menos de
     `EXTRA_MIN_SEP` Å. Es lo que aporta el espectro: la forma en λ que g, r de ZTF no ven.
5. Recalibración gris: la calibración absoluta de los espectros de WISeREP es heterogénea (de
   estrella estándar, ajustada a fotometría o arbitraria; 262 de 990 con unidades "Other"). Cada
   espectro se escala por la mediana de f_fot/f_sint en sus bandas ancla, con la fotometría
   interpolada (log f lineal en t) entre puntos a ≤ `max_gap` días a cada lado. Sin ancla, el
   espectro se descarta. Así el espectro solo aporta colores y forma, no el flujo absoluto.
6. Puntos de salida (origin = "spec"):
   - bandas nuevas: todos;
   - bandas del objeto: solo donde no hay fotometría de esa banda a ≤ `GAP_KEEP` días (rellenan
     huecos en t; donde hay fotometría serían el mismo dato dos veces).
   Error: piso `floor_mag` (0.1 mag) más la dispersión de la escala entre bandas ancla.

Escribe `out/icbl_spec/{spectra,synphot}.csv`.
"""
import argparse
import glob
import io
import json
import math
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import zipfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "catalog", "objects", "scripts"))
from _common import raw_dir  # noqa: E402
from mw_extinction import a_lambda  # noqa: E402
from spec_recal import gray_scale  # noqa: E402
from spec_synphot import UJY, band_fnu  # noqa: E402

SOURCE_ID = "wiserep_icbl"
SEARCH = "https://www.wiserep.org/search/spectra"
UA = {"User-Agent": "Mozilla/5.0 (ALCeS templates research script)"}
TYPE_ICBL = 7

# Semiancho (Å) de los top-hat por banda fotométrica, centrados en la λ_eff de la tabla.
HALF_WIDTH = {"u": 350, "U": 350, "B": 500, "g": 700, "V": 450, "r": 700, "R": 800, "i": 750,
              "I": 800, "z": 600, "ztfg": 700, "ztfr": 800, "ztfi": 900, "atlasc": 1100,
              "atlaso": 1300}
EXTRA = {"specU": (3300.0, 3950.0), "speci": (6900.0, 8400.0), "specz": (8300.0, 9500.0)}
EXTRA_MIN_SEP = 600.0   # Å entre una banda nueva y la fotometría más cercana
GAP_KEEP = 2.0          # días: sintéticos en bandas del objeto solo donde no hay fotometría


def half_width(band):
    b = band.replace("'", "")
    for pre in ("ptf",):
        if b.startswith(pre):
            b = b[len(pre):]
    return HALF_WIDTH.get(b, HALF_WIDTH.get(band, 600))


# ------------------------------------------------------------------------------- descarga
def query(params, key, path=None, refresh=False):
    """GET a /search/spectra; devuelve los bytes (zip). Con `path`, caché en disco."""
    if path and os.path.exists(path) and not refresh:
        with open(path, "rb") as f:
            return f.read()
    q = dict(params, personal_api_key=key)
    url = SEARCH + "?" + urllib.parse.urlencode(q, doseq=True)
    req = urllib.request.Request(url, headers=UA)
    for attempt in range(4):
        # Una conexión quedó colgada >15 min (2026-11-14): timeout corto y reintentos.
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            break
        except OSError:
            if attempt == 3:
                raise
            time.sleep(10.0 * (attempt + 1))
    if path:
        with open(path, "wb") as f:
            f.write(data)
    time.sleep(1.0)
    return data


def zip_json(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        name = next(n for n in z.namelist() if n.endswith(".json"))
        return json.loads(z.read(name).decode("utf-8"))


def fetch_meta(key, refresh=False, per_page=250):
    d = os.path.join(raw_dir(SOURCE_ID), "meta")
    os.makedirs(d, exist_ok=True)
    rows, page = [], 0
    while True:
        data = query({"type[]": TYPE_ICBL, "format": "json", "num_page": per_page, "page": page},
                     key, os.path.join(d, f"p{page}.zip"), refresh)
        got = zip_json(data)
        rows += got
        if len(got) < per_page:
            break
        page += 1
    return pd.DataFrame(rows)


def _norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def fetch_files(meta, key, refresh=False, per_page=50):
    """Descarga los ASCII de `meta` (por páginas de la búsqueda por objeto) y devuelve
    {id de espectro: ruta local}."""
    d = os.path.join(raw_dir(SOURCE_ID), "files")
    os.makedirs(d, exist_ok=True)
    out = {}
    for objid, g in meta.groupby("objid"):
        have = {r.id: os.path.join(d, r.asciifile) for r in g.itertuples()}
        if not refresh and all(os.path.exists(p) for p in have.values()):
            out.update(have)
            continue
        name = g["iauname"].iloc[0] or str(g["obj_rep_internal_name"].iloc[0])
        page = 0
        while True:
            data = query({"name": name, "format": "json", "files_type": "ascii",
                          "num_page": per_page, "page": page}, key)
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                n_meta = len(zip_json(data))
                members = [n for n in z.namelist() if not n.endswith(".json")]
                for r in g.itertuples():
                    if r.id in out:
                        continue
                    target = _norm(r.asciifile)
                    m = [n for n in members if _norm(n) and target.startswith(_norm(n))]
                    if not m:
                        continue
                    p = os.path.join(d, r.asciifile)
                    with open(p, "wb") as f:
                        f.write(z.read(m[0]))
                    out[r.id] = p
            if n_meta < per_page:
                break
            page += 1
    return out


# ------------------------------------------------------------------------------- espectros
def read_ascii(path, wl_unit="Angstrom", flux_unit=""):
    """(λ [Å], f_λ en unidades arbitrarias) de un ASCII de WISeREP; None si no se puede leer."""
    try:
        with open(path, encoding="latin-1") as f:
            lines = [ln for ln in f if ln.strip() and not ln.lstrip().startswith(("#", "!", "%"))]
        rows = []
        for ln in lines:
            parts = re.split(r"[\s,;]+", ln.strip())
            try:
                rows.append([float(parts[0]), float(parts[1])])
            except (ValueError, IndexError):
                continue
        a = np.array(rows, float)
    except OSError:
        return None
    if a.ndim != 2 or a.shape[0] < 20:
        return None
    wave, flux = a[:, 0], a[:, 1]
    if str(wl_unit).lower() == "nm":
        wave = wave * 10.0
    if str(flux_unit).strip().lower() in ("jy", "mjy", "ujy"):
        flux = flux * 2.99792458e18 / wave ** 2  # f_nu -> f_λ (escala arbitraria)
    o = np.argsort(wave)
    return wave[o], flux[o]


def band_set(phot_bands):
    """{banda: (lo, hi, λ_eff)} de anclas (bandas del objeto) y nuevas (EXTRA)."""
    anchors = {b: (lam - half_width(b), lam + half_width(b), lam) for b, lam in phot_bands.items()}
    lams = np.array(list(phot_bands.values()), float)
    extra = {}
    for b, (lo, hi) in EXTRA.items():
        c = 0.5 * (lo + hi)
        if lams.size == 0 or np.min(np.abs(lams - c)) > EXTRA_MIN_SEP:
            extra[b] = (lo, hi, c)
    return anchors, extra


def recalibrate(wave, flam, mjd, ebv, phot, max_gap=3.0, floor_mag=0.1):
    """Puntos sintéticos recalibrados de un espectro. `phot`: {banda: (mjd, fnu, λ_eff)} de la
    fotometría del objeto. Devuelve (filas, escala, n_anclas)."""
    phot_l = {b: v[2] for b, v in phot.items()}
    anchors, extra = band_set(phot_l)
    corr = 10 ** (0.4 * a_lambda(wave, ebv)) if np.isfinite(ebv) else 1.0
    fl = flam * corr
    syn = {}
    for b, (lo, hi, lam) in {**anchors, **extra}.items():
        f = band_fnu(wave, fl, lo, hi)
        if np.isfinite(f) and f > 0:
            syn[b] = (f / UJY, lam)
    scale, scat, n = gray_scale({b: v[0] for b, v in syn.items() if b in anchors},
                                {b: v[:2] for b, v in phot.items()}, mjd, max_gap)
    if n == 0:
        return [], math.nan, 0
    err_rel = math.hypot(floor_mag * math.log(10) / 2.5, scat)
    rows = []
    for b, (f, lam) in syn.items():
        if b in anchors:
            t_ph = phot[b][0]
            if t_ph.size and np.min(np.abs(t_ph - mjd)) <= GAP_KEEP:
                continue
        fs = f * scale
        rows.append({"band": b, "lambda_eff": lam, "fnu_ujy": fs, "fnu_err_ujy": fs * err_rel,
                     "anchor": b in anchors})
    return rows, scale, n


# ------------------------------------------------------------------------------- muestra
def icbl_objects(out_dir):
    """DataFrame (sample, sn, keys, ebv_mw) y fotometría {(sample, sn): {banda: (mjd, f, λ)}}."""
    objs, phot = [], {}

    def add(sample, sn, keys, ebv, ph):
        objs.append({"sample": sample, "sn": sn, "keys": {_norm(k) for k in keys if k},
                     "ebv_mw": ebv})
        phot[(sample, sn)] = {b: (g["mjd"].to_numpy(float), g["fnu_ujy"].to_numpy(float),
                                  float(g["lambda_eff"].median()))
                              for b, g in ph.groupby("band")
                              if g["lambda_eff"].median() < 10000}

    def load(sample, phot_files, type_filter=False):
        s = pd.read_csv(os.path.join(out_dir, sample, "sample.csv"), dtype={"sn": str})
        if type_filter:
            s = s[s["type"] == "Ic-BL"]
        ph = pd.concat([pd.read_csv(os.path.join(out_dir, sample, f), dtype={"sn": str})
                        for f in phot_files if os.path.exists(os.path.join(out_dir, sample, f))],
                       ignore_index=True)
        if "in_sample" in ph:
            ph = ph[ph["in_sample"]]
        ph = ph[ph["fnu_ujy"].notna()]
        for r in s.itertuples():
            keys = [r.sn, re.sub(r"^SN", "", r.sn)]
            if hasattr(r, "iau") and isinstance(r.iau, str):
                keys += [r.iau, re.sub(r"^(SN|AT)", "", r.iau)]
            add(sample, r.sn, keys, getattr(r, "ebv_mw", math.nan), ph[ph["sn"] == r.sn])

    load("ztf_icbl", ["photometry.csv", "photometry_forced.csv"])
    load("ptf_icbl", ["photometry.csv"])
    load("csp_sesn", ["photometry.csv"], type_filter=True)
    load("cfa_sesn", ["photometry.csv"], type_filter=True)
    if os.path.exists(os.path.join(out_dir, "osc_icbl", "sample.csv")):
        load("osc_icbl", ["photometry.csv"])  # Ic-BL del censo con fotometría de OSC (2026-12-05)
    return pd.DataFrame(objs), phot


def match(meta, objs):
    """Columna (sample, sn) de cada espectro de `meta`, por nombre IAU o interno."""
    idx = {}
    for r in objs.itertuples():
        for k in r.keys:
            idx.setdefault(k, (r.sample, r.sn))
    out = []
    for r in meta.itertuples():
        names = [r.iauname or ""] + str(r.internal_names or "").split(",")
        hit = None
        for n in names:
            n = _norm(n)
            if n and n in idx:
                hit = idx[n]
                break
        out.append(hit)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-gap", type=float, default=3.0)
    ap.add_argument("--floor-mag", type=float, default=0.1)
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "out", "icbl_spec"))
    args = ap.parse_args(argv)
    key = os.environ.get("WISEREP_API_KEY")
    if not key:
        sys.exit("falta WISEREP_API_KEY (variable de entorno)")
    os.makedirs(args.out, exist_ok=True)

    meta = fetch_meta(key, args.refresh)
    meta = meta[meta["spectype_name"] == "Object"].copy()
    objs, phot = icbl_objects(os.path.join(HERE, "out"))
    hits = match(meta, objs)
    meta["sample"] = [h[0] if h else None for h in hits]
    meta["sn"] = [h[1] if h else None for h in hits]
    meta = meta[meta["sn"].notna()].copy()
    meta["mjd"] = meta["jd"] - 2400000.5
    files = fetch_files(meta, key, args.refresh)
    meta["path"] = meta["id"].map(files)

    ebv = {(r.sample, r.sn): r.ebv_mw for r in objs.itertuples()}
    rows, log = [], []
    for r in meta.itertuples():
        st = {"spec_id": r.id, "sample": r.sample, "sn": r.sn, "mjd": r.mjd, "file": r.asciifile,
              "tel_inst": r.tel_inst, "units": r.units_name, "flux_calib": r.flux_calib_name,
              "scale": math.nan, "n_anchor": 0, "n_points": 0, "status": ""}
        sp = read_ascii(r.path, r.wl_unit_name, r.units_name) if isinstance(r.path, str) else None
        if sp is None:
            st["status"] = "sin_archivo" if not isinstance(r.path, str) else "ilegible"
            log.append(st)
            continue
        pts, scale, n_anchor = recalibrate(sp[0], sp[1], r.mjd, ebv[(r.sample, r.sn)],
                                           phot[(r.sample, r.sn)], args.max_gap, args.floor_mag)
        st.update(scale=scale, n_anchor=n_anchor, n_points=len(pts),
                  status="ok" if pts else ("sin_ancla" if n_anchor == 0 else "sin_puntos_nuevos"))
        log.append(st)
        for p in pts:
            rows.append({"sample": r.sample, "sn": r.sn, "mjd": r.mjd, **p, "origin": "spec",
                         "spec_id": r.id, "file": r.asciifile})
    log = pd.DataFrame(log)
    log.to_csv(os.path.join(args.out, "spectra.csv"), index=False, float_format="%.6g")
    syn = pd.DataFrame(rows)
    syn.to_csv(os.path.join(args.out, "synphot.csv"), index=False, float_format="%.6g")
    print(f"{len(meta)} espectros cruzados de {meta['sn'].nunique()} Ic-BL; estados: "
          f"{log['status'].value_counts().to_dict()}; {len(syn)} puntos sintéticos de "
          f"{syn['sn'].nunique() if len(syn) else 0} SN -> {args.out}")
    if len(syn):
        print(syn.groupby("band").size().to_dict())
    return 0


if __name__ == "__main__":
    sys.exit(main())
