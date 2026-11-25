"""Lista de SN cercanas (z_CMB < Z_HF) de las muestras de templates y sus galaxias anfitrionas.

Lo usan los scripts de distancias independientes (cosmicflows4_hosts, cosmicflows3_hosts,
ned_d_hosts). Solo libreria estandar + pandas.

- Muestras y z_CMB: las de `assemble/distances.py` (mismas funciones), con las coordenadas de las
  partes del catalogo SIN contar las fuentes de distancias (para que el resultado no dependa de
  estas mismas filas).
- Galaxia anfitriona, del paper de cada muestra:
    csp_snii: Gutierrez+17, columna "Host Galaxy" de table_info.tex (fuente LaTeX de arXiv:1709.02487)
    csp_sesn: Stritzinger+18, columna Host de J/A+A/609/A134/table1 (VizieR)
    cfa_sesn: Bianco+14, columnas Gal y LEDAname de J/ApJS/213/19/snsample (VizieR)
- PGC y coordenadas de la galaxia: HyperLEDA (espejo atlas.obs-hp.fr, API fG.cgi, CSV), por nombre.
"""
import io
import math
import os
import re
import sys
import tarfile
import urllib.parse

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from _common import UA, fetch, raw_dir  # noqa: E402

ASSEMBLE = os.path.normpath(os.path.join(HERE, "..", "..", "..", "assemble"))
sys.path.insert(0, ASSEMBLE)
import distances as D  # noqa: E402
from viability import Z_HF, norm_name  # noqa: E402

DIST_SOURCES = {"cosmicflows4_hosts", "cosmicflows3_hosts", "ned_d_hosts"}
HOSTS_SID = "lowz_hosts"
VIZIER = ["https://vizier.cds.unistra.fr/viz-bin/asu-tsv", "https://vizier.idia.ac.za/viz-bin/asu-tsv"]
GUTIERREZ_SRC = "https://arxiv.org/src/1709.02487"
LEDA = ("http://atlas.obs-hp.fr/hyperleda/fG.cgi?n=meandata&c=o&o={name}&of=1,leda,simbad"
        "&nra=l&nakd=1&d=pgc,objname,al2000,de2000,v&sql=&ob=&a=csv%5B%2C%5D")

# Tipo de la muestra -> subclase de validate_catalog.SUBCLASSES ("Ic/Ic-BL" es ambiguo).
SUBCLASS = {"Ib": "Ib", "IIb": "IIb", "Ic": "Ic", "Ic-BL": "Ic-BL", "Ibn": "Ibn",
            "Ca-rich": "Ca-rich"}


def vizier_tsv(query, path):
    """Descarga una consulta asu-tsv (prueba CDS y luego el espejo IDIA) y la lee."""
    if not (os.path.exists(path) and os.path.getsize(path) > 0):
        last = None
        for base in VIZIER:
            try:
                fetch(f"{base}?{query}", path)
                break
            except Exception as e:  # noqa: BLE001
                last = e
        else:
            raise RuntimeError(f"VizieR no responde para {query}: {last}")
    return read_tsv(path)


def read_tsv(path):
    with open(path, encoding="latin-1") as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip() and not ln.startswith("#")]
    if not lines:
        return pd.DataFrame()
    head = lines[0].split("\t")
    data = [ln.split("\t") for ln in lines[3:]]  # header, unidades, guiones
    return pd.DataFrame(data, columns=head).apply(lambda c: c.str.strip())


def _clean_tex(s):
    s = s.replace("–", "-").replace("$", "").replace("\\", "")
    return re.sub(r"\s+", " ", s).strip()


def gutierrez_hosts():
    d = raw_dir(HOSTS_SID)
    src = fetch(GUTIERREZ_SRC, os.path.join(d, "arxiv_1709.02487_src.tar.gz"))
    with tarfile.open(src, "r:*") as t:
        text = t.extractfile(t.getmember("table_info.tex")).read().decode("utf-8", "replace")
    out = {}
    for ln in text.splitlines():
        ln = ln.split("%")[0]
        cells = [c.strip() for c in ln.split("&")]
        if len(cells) < 5 or not re.match(r"^(\d{4}[A-Za-z]{0,2}|\d{3,6})$", cells[0]):
            continue
        out[norm_name(cells[0])] = _clean_tex(cells[1])
    return out


def stritzinger_hosts():
    p = os.path.join(raw_dir(HOSTS_SID), "s18_table1.tsv")
    t = vizier_tsv("-source=J/A%2BA/609/A134/table1&-out=SN,Host&-out.max=unlimited", p)
    return {norm_name(r.SN): r.Host for r in t.itertuples() if r.Host not in ("", "---", "anonymous")}


def bianco_hosts():
    p = os.path.join(raw_dir(HOSTS_SID), "b14_snsample.tsv")
    t = vizier_tsv("-source=J/ApJS/213/19/snsample&-out=SN,Gal,LEDAname&-out.max=unlimited", p)
    out = {}
    for r in t.itertuples():
        if r.Gal and r.Gal != "Anonymous":
            out[norm_name(r.SN)] = (r.LEDAname or r.Gal)
    return out


def leda_lookup(name):
    """Nombre de galaxia -> dict(pgc, objname, ra, dec, v) con HyperLEDA, o None."""
    d = os.path.join(raw_dir(HOSTS_SID), "leda")
    os.makedirs(d, exist_ok=True)
    safe = re.sub(r"[^A-Za-z0-9+-]", "_", name)
    p = fetch(LEDA.format(name=urllib.parse.quote(name)), os.path.join(d, f"{safe}.csv"))
    with open(p, encoding="latin-1") as f:
        rows = [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
    if len(rows) < 2:
        return None
    pgc, objname, ra_h, dec, v = (rows[1].split(",") + [""] * 5)[:5]
    if not pgc.strip().isdigit():
        return None
    return {"pgc": int(pgc), "leda_name": objname.strip(), "host_ra": 15.0 * float(ra_h),
            "host_dec": float(dec), "host_v": float(v) if v.strip() else math.nan}


def targets():
    """DataFrame con una fila por (muestra, SN) de z_CMB < Z_HF y su galaxia anfitriona."""
    parts = D.load_catalog_parts(os.path.join(HERE, "..", "parts"))
    parts = parts[~parts["source_id"].isin(DIST_SOURCES)]
    samples = {k: pd.read_csv(p, dtype={"sn": str}) for k, p in D.SAMPLES.items()
               if os.path.exists(p)}
    d = D.assign(samples, parts)
    d = d[d["z_cmb"] < Z_HF].copy()
    types = {}
    for k, smp in samples.items():
        for _, r in smp.iterrows():
            types[(k, r["sn"])] = r["type"] if "type" in smp.columns else "II"
    d["subclass"] = [("II" if s == "csp_snii" else SUBCLASS.get(types[(s, n)], "SN-other"))
                     for s, n in zip(d["sample"], d["sn"])]
    host_tab = {"csp_snii": gutierrez_hosts(), "csp_sesn": stritzinger_hosts(),
                "cfa_sesn": bianco_hosts()}
    # Muestras con columna `host` propia (p. ej. ptf_icbl); las demás, sin host conocido.
    for k, smp in samples.items():
        if k not in host_tab:
            host_tab[k] = ({norm_name(n): str(h) for n, h in zip(smp["sn"], smp["host"])
                            if isinstance(h, str) and h and not h.startswith("Anon")}
                           if "host" in smp.columns else {})
    d["host"] = [host_tab[s].get(norm_name(n), "") for s, n in zip(d["sample"], d["sn"])]
    cache = {}
    for col in ("pgc", "leda_name", "host_ra", "host_dec", "host_v"):
        d[col] = None
    for i, r in d.iterrows():
        if not r["host"]:
            continue
        if r["host"] not in cache:
            cache[r["host"]] = leda_lookup(r["host"])
        info = cache[r["host"]]
        if info:
            for k, v in info.items():
                d.at[i, k] = v
    # Distancia por redshift (H0=70) para la comprobacion de 1 mag.
    d["mu_hubble"] = [float(D.mu_from_dl(D.dl_mpc(z))[0]) if z > 0 else math.nan
                      for z in d["z_cmb"]]
    return d.reset_index(drop=True)


def write_dist_part(rows, source_id):
    """Como _common.write_part, pero con las columnas de distancias y notes."""
    from _common import COLUMNS, PARTS
    cols = COLUMNS[:]
    i = cols.index("dist_method") + 1
    cols[i:i] = ["dist_mod_err", "dist_ref"]
    cols.append("notes")
    df = pd.DataFrame(rows, columns=cols).fillna("")
    for c in cols:
        df[c] = df[c].map(lambda v: (f"{v:.6g}" if isinstance(v, float) else str(v)))
    df = df.sort_values("sn_name", kind="stable").reset_index(drop=True)
    os.makedirs(PARTS, exist_ok=True)
    out = os.path.join(PARTS, f"{source_id}.csv")
    df.to_csv(out, index=False, lineterminator="\n")
    print(f"{out}: {len(df)} filas")
    return df


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    t = targets()
    print(t[["sample", "sn", "z_cmb", "subclass", "host", "pgc", "leda_name", "host_v",
             "mu_hubble"]].to_string())
