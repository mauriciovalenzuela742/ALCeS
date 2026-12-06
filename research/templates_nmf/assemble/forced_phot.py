"""Fotometría forzada de las Ic-BL de ZTF: ZTF Forced Photometry Service (IRSA) y ATLAS.

Uso:
    python forced_phot.py submit-ztf  [--sample out/ztf_icbl/sample.csv]   # pide (máx. 100 a la vez)
    python forced_phot.py fetch-atlas [--sample ...]                      # pide, espera y guarda
    python forced_phot.py build                                           # procesa lo que haya

Por qué: las curvas de ALeRCE (`build_ztf_icbl.py`) son detecciones de alertas (≥5σ). Para
templates publicables hace falta flujo forzado en todas las épocas, incluida la subida y la cola
débil. ATLAS agrega además las bandas c y o (cuatro longitudes de onda en total con ZTF g y r).

Credenciales: solo desde variables de entorno, nunca en el repo.
    ZTF_FPS_EMAIL, ZTF_FPS_USERPASS     (registro por correo a ztf@ipac.caltech.edu)
    ATLAS_USER, ATLAS_PASS              (cuenta en https://fallingstar-data.com/forcedphot/)

ZTF FPS (Masci et al., "Generating Lightcurves from Forced PSF-fit Photometry on ZTF Difference
Images", v2.3, 2022-04-06):
- Pedido: `requestForcedPhotometry.cgi?ra=&dec=&jdstart=&jdend=&email=&userpass=`, con la
  autenticación HTTP fija del servicio (ztffps / dontgocrazy!, publicada en el documento).
  Máximo 100 posiciones en cola. Los resultados llegan por correo como enlaces a tablas ASCII:
  se guardan en `catalog/objects/raw/ztf_fps/<oid>.txt` (a mano o con el enlace del correo).
- Proceso (secciones 8-12): `procstatus` 0 (se descarta 56 = píxeles malos y los demás códigos);
  línea base por (field, filter) con la mediana de las épocas sin SN (antes de la explosión o
  muy tarde), restada; errores × √<forcediffimchisq> si ese promedio supera 1; flujo calibrado
  f[µJy] = forcediffimflux · 10^(-0.4 (zpdiff − 23.9)). Se exigen ≥ `MIN_BASE` épocas de línea
  base; si no las hay, la línea base queda en 0 y la SN se marca (`baseline_ok=False`).

ATLAS (https://fallingstar-data.com/forcedphot/apiguide/ y /resultdesc/):
- Token en `/api-token-auth/`; pedido en `/queue/` (ra, dec, mjd_min, mjd_max); se consulta la
  tarea hasta que tenga `finishtimestamp` y se baja `result_url`. 429 → esperar `Retry-After`.
- Columnas: MJD, m, dm, uJy, duJy, F (c u o), err, chi/N, ... , mag5sig, Sky, Obs.
- Proceso: `err == 0`, `duJy > 0`, chi/N ≤ `ATLAS_MAX_CHI`; línea base por filtro como en ZTF; las
  ~4 exposiciones de cada noche se promedian con pesos (práctica estándar de ATLAS).

Salida: `out/ztf_icbl/photometry_forced.csv` con las columnas de `photometry.csv` más `survey`,
y `out/ztf_icbl/forced_summary.csv` (una fila por SN y survey, con la línea base).
"""
import argparse
import base64
import glob
import io
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "catalog", "objects", "scripts"))
from _common import RAW  # noqa: E402
from mw_extinction import a_lambda  # noqa: E402

ZTF_URL = "https://ztfweb.ipac.caltech.edu/cgi-bin/requestForcedPhotometry.cgi"
ZTF_STATUS = "https://ztfweb.ipac.caltech.edu/cgi-bin/getForcedPhotometryRequests.cgi"
ZTF_BASE = "https://ztfweb.ipac.caltech.edu"
ZTF_AUTH = ("ztffps", "dontgocrazy!")  # credencial fija del servicio, publicada por IPAC
ATLAS_URL = "https://fallingstar-data.com/forcedphot"
# λ_eff en Å (SVO Filter Profile Service).
LAMBDA = {"ztfg": 4746.5, "ztfr": 6366.4, "ztfi": 7829.0, "atlasc": 5182.4, "atlaso": 6629.8}
ZTF_FILTER = {"ZTF_g": "ztfg", "ZTF_r": "ztfr", "ZTF_i": "ztfi"}
PRE_DAYS = 100.0     # pedir desde 100 d antes de la primera detección (línea base)
POST_DAYS = 500.0    # y hasta 500 d después (cola y línea base tardía)
BASE_BEFORE = 30.0   # épocas de línea base: más de 30 d antes de la primera detección ...
BASE_AFTER = 400.0   # ... o más de 400 d después (Ic-BL ya bajo el límite)
MIN_BASE = 10
ATLAS_MAX_CHI = 3.0
ATLAS_RETRIES = 8    # reintentos ante cortes de red o errores 5xx
UJY_ZP = 23.9


# ------------------------------------------------------------------------------- utilidades
def _env(name):
    v = os.environ.get(name)
    if not v:
        raise SystemExit(f"falta la variable de entorno {name}")
    return v


def baseline(t, f, t_first, before=BASE_BEFORE, after=BASE_AFTER, min_n=MIN_BASE):
    """(mediana, n) de las épocas sin SN; (0, n) si son menos de min_n."""
    sel = (t < t_first - before) | (t > t_first + after)
    n = int(sel.sum())
    return (float(np.median(f[sel])) if n >= min_n else 0.0), n


def nightly_mean(d, flux="flux", err="err"):
    """Promedio pesado por (banda, noche)."""
    d = d.assign(night=np.floor(d["mjd"] + 0.5), w=1.0 / d[err] ** 2)
    g = d.groupby(["band", "night"], as_index=False)
    out = g.apply(lambda x: pd.Series({
        "mjd": np.average(x["mjd"], weights=x["w"]),
        flux: np.average(x[flux], weights=x["w"]),
        err: 1.0 / math.sqrt(x["w"].sum()), "n_exp": len(x)}), include_groups=False)
    return out.drop(columns="night")


# ------------------------------------------------------------------------------- ZTF FPS
def ztf_request_url(ra, dec, jdstart, jdend, email, userpass):
    q = urllib.parse.urlencode({"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "jdstart": f"{jdstart:.5f}",
                                "jdend": f"{jdend:.5f}", "email": email, "userpass": userpass})
    return f"{ZTF_URL}?{q}"


def read_ztf_fps(path):
    """Tabla ASCII de ZTF FPS: el encabezado de columnas es la línea que empieza con ' index'."""
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.readlines()
    head = next(i for i, ln in enumerate(lines) if ln.strip().startswith("index"))
    cols = lines[head].replace(",", " ").split()
    return pd.read_csv(io.StringIO("".join(lines[head + 1:])), sep=r"\s+", names=cols,
                       comment="#", na_values=["null", "NaN"])


def process_ztf(t, t_first_mjd):
    """Flujo forzado calibrado por época (µJy), con línea base y reescalado de errores."""
    t = t[t["procstatus"].astype(str).str.strip().isin(["0"])].copy()
    t = t.dropna(subset=["forcediffimflux", "forcediffimfluxunc", "zpdiff"])
    t["mjd"] = t["jd"] - 2400000.5
    rows, summ = [], []
    for (field, filt), g in t.groupby(["field", "filter"]):
        band = ZTF_FILTER.get(str(filt))
        if band is None:
            continue
        f, e = g["forcediffimflux"].to_numpy(float), g["forcediffimfluxunc"].to_numpy(float)
        base, nb = baseline(g["mjd"].to_numpy(), f, t_first_mjd)
        chi = float(np.nanmean(g["forcediffimchisq"])) if "forcediffimchisq" in g else 1.0
        scale = math.sqrt(chi) if chi > 1 else 1.0
        k = 10 ** (-0.4 * (g["zpdiff"].to_numpy(float) - UJY_ZP))
        rows.append(pd.DataFrame({"mjd": g["mjd"].to_numpy(), "band": band,
                                  "flux": (f - base) * k, "err": e * scale * k,
                                  "field": field}))
        summ.append({"survey": "ZTF", "band": band, "field": field, "n": len(g), "baseline": base,
                     "n_baseline": nb, "baseline_ok": nb >= MIN_BASE, "err_scale": scale})
    if not rows:
        return pd.DataFrame(), pd.DataFrame(summ)
    # Campos sin línea base (< MIN_BASE épocas sin SN; suelen ser campos secundarios con pocas
    # épocas): se descartan si la misma banda tiene otro campo con línea base (2026-12-05).
    sm = pd.DataFrame(summ)
    ok_band = set(sm.loc[sm["baseline_ok"], "band"])
    sm["used"] = sm["baseline_ok"] | ~sm["band"].isin(ok_band)
    keep = {(r.band, r.field) for r in sm[sm["used"]].itertuples()}
    rows = [r for r in rows if (r["band"].iloc[0], r["field"].iloc[0]) in keep]
    return pd.concat(rows, ignore_index=True), sm


def submit_ztf(sample, email, userpass, max_jobs=100):
    auth = base64.b64encode(f"{ZTF_AUTH[0]}:{ZTF_AUTH[1]}".encode()).decode()
    done = []
    sample = sample[np.isfinite(sample["first_det_mjd"])]   # sin fecha no hay rango de jd
    for s in sample.head(max_jobs).itertuples():
        jd0 = s.first_det_mjd + 2400000.5
        url = ztf_request_url(s.ra, s.dec, jd0 - PRE_DAYS, jd0 + POST_DAYS, email, userpass)
        req = urllib.request.Request(url, headers={"Authorization": f"Basic {auth}"})
        try:
            with urllib.request.urlopen(req, timeout=120) as f:
                ok, txt = f.status == 200, f.read().decode("utf-8", "replace")
        except urllib.error.URLError as e:
            ok, txt = False, f"{type(e).__name__}: {e}"
        # Respuesta del servicio sin HTML (sin la URL del pedido, que lleva la clave).
        msg = " ".join(re.sub(r"<[^>]+>", " ", txt).split())[:300].replace(userpass, "***")
        done.append({"sn": s.sn, "submitted": ok, "response": msg,
                     "time": time.strftime("%Y-%m-%dT%H:%M:%S")})
        time.sleep(1.0)
    return pd.DataFrame(done)


def _ztf_get(url, secret=None, timeout=300):
    auth = base64.b64encode(f"{ZTF_AUTH[0]}:{ZTF_AUTH[1]}".encode()).decode()
    req = urllib.request.Request(url, headers={"Authorization": f"Basic {auth}"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as f:
            return f.read().decode("utf-8", "replace")
    except urllib.error.URLError as e:
        # Sin la URL: la consulta de estado lleva la clave en la query.
        raise RuntimeError(f"{type(e).__name__} {getattr(e, 'code', '')}") from None


def ztf_status(email, userpass):
    """Pedidos recientes de la cuenta (tabla HTML del servicio): reqId, ra, dec, rutas."""
    q = urllib.parse.urlencode({"email": email, "userpass": userpass,
                                "option": "All recent jobs", "action": "Query Database"})
    return parse_status(_ztf_get(f"{ZTF_STATUS}?{q}"))


def parse_status(html):
    """Tabla HTML de getForcedPhotometryRequests.cgi -> DataFrame (una fila por pedido)."""
    rows = []
    for tr in re.findall(r"<tr>(.*?)</tr>", html, flags=re.S | re.I):
        cells = [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<td[^>]*>(.*?)</td>", tr, flags=re.S | re.I)]
        if cells and cells[0].isdigit():
            rows.append(cells)
    head = re.findall(r"<th[^>]*>(.*?)</th>", html, flags=re.S | re.I)
    head = [re.sub(r"<[^>]+>", "", h).strip() for h in head]
    return pd.DataFrame(rows, columns=head[:len(rows[0])] if rows else head)


def fetch_ztf(sample, email, userpass, out, max_sep=0.5):
    """Baja las curvas terminadas y las asocia a cada SN por posición (≤ `max_sep` segundos de arco).
    Si una SN tiene varios pedidos, queda el más reciente con curva. Escribe `<out>/<sn>.txt`."""
    st = ztf_status(email, userpass)
    cols = {c.lower(): c for c in st.columns}
    lc_col = next(c for k, c in cols.items() if "lightcurve" in k)
    ra, dec = st[cols["ra"]].astype(float).to_numpy(), st[cols["dec"]].astype(float).to_numpy()
    rid = st[next(c for k, c in cols.items() if k.startswith("reqid"))].astype(int).to_numpy()
    os.makedirs(out, exist_ok=True)
    log = []
    for s in sample.itertuples():
        sep = 3600 * np.hypot((ra - s.ra) * np.cos(np.radians(s.dec)), dec - s.dec)
        ok = np.flatnonzero((sep <= max_sep) & st[lc_col].str.endswith(".txt").to_numpy())
        if ok.size == 0:
            log.append({"sn": s.sn, "reqid": "", "status": "sin_curva"})
            continue
        i = ok[np.argmax(rid[ok])]
        path = os.path.join(out, f"{s.sn}.txt")
        if not os.path.exists(path):
            try:
                txt = _ztf_get(ZTF_BASE + st[lc_col].iloc[i])
            except RuntimeError as e:
                log.append({"sn": s.sn, "reqid": rid[i], "status": f"falla {e}"})
                continue
            with open(path, "w", encoding="utf-8") as f:
                f.write(txt)
            time.sleep(0.5)
        log.append({"sn": s.sn, "reqid": rid[i], "status": "ok"})
    return pd.DataFrame(log), len(st)


# ------------------------------------------------------------------------------- ATLAS
def _atlas(method, url, token=None, data=None):
    headers = {"Accept": "application/json"}
    if token:
        headers["Authorization"] = f"Token {token}"
    body = urllib.parse.urlencode(data).encode() if data else None
    fails = 0
    while True:
        req = urllib.request.Request(url, data=body, headers=headers, method=method)
        try:
            with urllib.request.urlopen(req, timeout=120) as f:
                txt = f.read().decode("utf-8", "replace")
                return f.status, txt
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(int(e.headers.get("Retry-After", 10)))
                continue
            if e.code >= 500 and fails < ATLAS_RETRIES:
                fails += 1
                time.sleep(30 * fails)
                continue
            raise
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            # Cortes de red (p. ej. WinError 10060, 2026-11-29): reintentar con espera creciente.
            if fails >= ATLAS_RETRIES:
                raise
            fails += 1
            print(f"  ATLAS: {type(e).__name__} ({e}); reintento {fails}/{ATLAS_RETRIES}",
                  flush=True)
            time.sleep(30 * fails)


def atlas_token(user, password):
    _, txt = _atlas("POST", f"{ATLAS_URL}/api-token-auth/",
                    data={"username": user, "password": password})
    return json.loads(txt)["token"]


def atlas_fetch(token, ra, dec, mjd_min, mjd_max, poll=10.0, max_wait=1200.0, tries=2):
    """Pide y espera la curva. Si una tarea no termina en `max_wait` s (el 2026-12-05 una quedó
    colgada sin `finishtimestamp`), se borra y se pide de nuevo, hasta `tries` veces."""
    for k in range(tries):
        st, txt = _atlas("POST", f"{ATLAS_URL}/queue/", token,
                         {"ra": ra, "dec": dec, "mjd_min": mjd_min, "mjd_max": mjd_max})
        task = json.loads(txt)["url"]
        t0 = time.time()
        while time.time() - t0 < max_wait:
            _, txt = _atlas("GET", task, token)
            info = json.loads(txt)
            if info.get("finishtimestamp"):
                break
            time.sleep(poll)
        else:
            _atlas("DELETE", task, token)
            print(f"  ATLAS: tarea sin terminar en {max_wait:.0f} s; intento {k + 1}/{tries}",
                  flush=True)
            continue
        break
    else:
        raise TimeoutError(f"ATLAS no terminó en {tries} intentos")
    result = info.get("result_url")
    out = _atlas("GET", result, token)[1] if result else ""
    _atlas("DELETE", task, token)
    return out


def read_atlas(text):
    return pd.read_csv(io.StringIO(text.replace("###", "")), sep=r"\s+")


def process_atlas(t, t_first_mjd):
    t = t[(t["err"] == 0) & (t["duJy"] > 0) & (t["chi/N"] <= ATLAS_MAX_CHI)].copy()
    rows, summ = [], []
    for filt, g in t.groupby("F"):
        band = {"c": "atlasc", "o": "atlaso"}.get(str(filt))
        if band is None:
            continue
        base, nb = baseline(g["MJD"].to_numpy(), g["uJy"].to_numpy(float), t_first_mjd)
        rows.append(pd.DataFrame({"mjd": g["MJD"].to_numpy(), "band": band,
                                  "flux": g["uJy"].to_numpy(float) - base,
                                  "err": g["duJy"].to_numpy(float)}))
        summ.append({"survey": "ATLAS", "band": band, "field": "", "n": len(g), "baseline": base,
                     "n_baseline": nb, "baseline_ok": nb >= MIN_BASE, "err_scale": 1.0})
    if not rows:
        return pd.DataFrame(), pd.DataFrame(summ)
    return nightly_mean(pd.concat(rows, ignore_index=True)), pd.DataFrame(summ)


# ------------------------------------------------------------------------------- salida
def to_photometry(sn, z, ebv, d, survey):
    """Al formato de `photometry.csv`, corregido por la Vía Láctea. Conserva flujos negativos."""
    lam = d["band"].map(LAMBDA).to_numpy(float)
    amw = np.array([a_lambda(x, ebv) for x in lam]) if np.isfinite(ebv) else np.zeros(len(d))
    k = 10 ** (0.4 * amw)
    return pd.DataFrame({"sn": sn, "band": d["band"].to_numpy(), "mjd": d["mjd"].to_numpy(),
                         "lambda_eff": lam, "a_mw": amw, "fnu_ujy": d["flux"].to_numpy() * k,
                         "fnu_err_ujy": d["err"].to_numpy() * k, "lambda_rest": lam / (1 + z),
                         "type": "Ic-BL", "survey": survey})


def build(sample, raw):
    out, summ = [], []
    for s in sample.itertuples():
        for survey, pattern, reader, proc in (
                ("ZTF", os.path.join(raw, "ztf_fps", f"{s.sn}*.txt"), read_ztf_fps, process_ztf),
                ("ATLAS", os.path.join(raw, "atlas_fp", f"{s.sn}.txt"),
                 lambda p: read_atlas(open(p, encoding="utf-8").read()), process_atlas)):
            for path in sorted(glob.glob(pattern)):
                d, sm = proc(reader(path), s.first_det_mjd)
                if not d.empty:
                    out.append(to_photometry(s.sn, s.z_helio, s.ebv_mw, d, survey))
                summ.append(sm.assign(sn=s.sn, file=os.path.basename(path)))
    ph = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    sm = pd.concat(summ, ignore_index=True) if summ else pd.DataFrame()
    return ph, sm


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["submit-ztf", "fetch-ztf", "fetch-atlas", "build"])
    ap.add_argument("--sample", default=os.path.join(HERE, "out", "ztf_icbl", "sample.csv"))
    ap.add_argument("--only", nargs="*", default=None, help="submit-ztf: solo estas SN")
    ap.add_argument("--min-points", type=int, default=15,
                    help="solo pedir SN con al menos estos puntos de alertas")
    args = ap.parse_args(argv)
    out_dir = os.path.dirname(args.sample)
    sample = pd.read_csv(args.sample, dtype={"sn": str})
    todo = sample[sample["n_phot"].fillna(0) >= args.min_points]
    if args.only:
        todo = sample[sample["sn"].isin(args.only)]

    if args.cmd == "submit-ztf":
        log = submit_ztf(todo, _env("ZTF_FPS_EMAIL"), _env("ZTF_FPS_USERPASS"))
        path = os.path.join(out_dir, "ztf_fps_submitted.csv")
        log.to_csv(path, mode="a", header=not os.path.exists(path), index=False)
        print(f"{int(log['submitted'].sum())} pedidos a ZTF FPS; los resultados llegan por correo: "
              f"guardar cada tabla como catalog/objects/raw/ztf_fps/<oid>.txt")
    elif args.cmd == "fetch-ztf":
        log, n = fetch_ztf(sample, _env("ZTF_FPS_EMAIL"), _env("ZTF_FPS_USERPASS"),
                           os.path.join(RAW, "ztf_fps"))
        log.to_csv(os.path.join(out_dir, "ztf_fps_fetched.csv"), index=False)
        print(f"{n} pedidos en la cuenta; {log['status'].value_counts().to_dict()}")
    elif args.cmd == "fetch-atlas":
        d = os.path.join(RAW, "atlas_fp")
        os.makedirs(d, exist_ok=True)
        token = atlas_token(_env("ATLAS_USER"), _env("ATLAS_PASS"))
        for s in todo.itertuples():
            path = os.path.join(d, f"{s.sn}.txt")
            if os.path.exists(path):
                continue
            try:
                txt = atlas_fetch(token, s.ra, s.dec, s.first_det_mjd - PRE_DAYS,
                                  s.first_det_mjd + POST_DAYS)
            except (urllib.error.URLError, TimeoutError, ConnectionError, ValueError) as e:
                print(f"ATLAS {s.sn}: falló ({type(e).__name__}: {e}); sigo con el resto",
                      flush=True)
                continue
            with open(path, "w", encoding="utf-8") as f:
                f.write(txt)
            print(f"ATLAS {s.sn}: {max(txt.count(chr(10)) - 1, 0)} épocas", flush=True)
    else:
        ph, sm = build(sample, RAW)
        ph.to_csv(os.path.join(out_dir, "photometry_forced.csv"), index=False, float_format="%.10g")
        sm.to_csv(os.path.join(out_dir, "forced_summary.csv"), index=False, float_format="%.10g")
        n = ph["sn"].nunique() if not ph.empty else 0
        print(f"fotometría forzada de {n} SN ({len(ph)} puntos) -> {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
