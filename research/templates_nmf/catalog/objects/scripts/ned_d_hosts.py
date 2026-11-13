"""Distancias directas de NED-D (Steer+17) para SN cercanas, cuando mejoran a Cosmicflows.

Fuente: NED-D, pagina por galaxia https://ned.ipac.caltech.edu/cgi-bin/nDistance?name=<host>
(tabla "Individually Referenced Moduli and Distances", valores tal como se publicaron).

Regla (escrita aqui y en el .md):
  - Metodos aceptados. Nivel 1: Cepheids, TRGB, Maser/Masers. Nivel 2: SBF, PNLF, SNIa.
    No se usa Tully-Fisher de NED-D (mezcla escalas de H0 de 50 a 103 y relaciones de los 80;
    para TF se usan Cosmicflows-4 y -3), ni SN II, ni metodos fuera de la lista del profesor.
  - Para cada SN se toma el mejor nivel con al menos una medicion; mu = mediana de los modulos de
    ese nivel; error = max(mediana de los errores publicados, desviacion estandar de los modulos)
    (la desviacion solo si hay 2 o mas).
  - Se escribe fila solo si el nivel de NED-D es mejor (menor) que el de la fila de Cosmicflows
    para esa SN (objects/parts/cosmicflows4_hosts.csv y cosmicflows3_hosts.csv: correr antes), o si
    no hay fila de Cosmicflows. Con el mismo nivel gana Cosmicflows (escala homogenea).
"""
import html
import math
import os
import re
import statistics
import sys
import urllib.parse

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import PARTS, fetch, raw_dir  # noqa: E402
from _lowz_hosts import targets, write_dist_part  # noqa: E402

SID = "ned_d_hosts"
URL = "https://ned.ipac.caltech.edu/cgi-bin/nDistance?name={name}"
TIER = {"Cepheids": 1, "TRGB": 1, "Maser": 1, "Masers": 1, "SBF": 2, "PNLF": 2, "SNIa": 2}
ROW_RE = re.compile(r"<tr>(.*?)</tr>", re.S)
CELL_RE = re.compile(r"<td>(.*?)</td>", re.S)


def parse(path):
    with open(path, encoding="latin-1") as f:
        text = f.read()
    i = text.find("Individually Referenced")
    out = []
    for m in ROW_RE.finditer(text[i:] if i >= 0 else ""):
        cells = [html.unescape(re.sub(r"<[^>]+>", "", c)).strip() for c in CELL_RE.findall(m.group(1))]
        if len(cells) < 10:
            continue
        try:
            mu = float(cells[0])
        except ValueError:
            continue
        err = float(cells[1]) if re.fullmatch(r"[\d.]+", cells[1]) else math.nan
        out.append({"mu": mu, "err": err, "method": cells[3], "ref": cells[4], "sn": cells[6]})
    return out


def best(entries):
    by = {}
    for e in entries:
        t = TIER.get(e["method"])
        if t:
            by.setdefault(t, []).append(e)
    if not by:
        return None
    t = min(by)
    es = by[t]
    mus = [e["mu"] for e in es]
    errs = [e["err"] for e in es if math.isfinite(e["err"])]
    mu = statistics.median(mus)
    err = statistics.median(errs) if errs else math.nan
    if len(mus) >= 2:
        sd = statistics.pstdev(mus)
        err = sd if not math.isfinite(err) else max(err, sd)
    methods = sorted({e["method"] for e in es})
    refs = sorted({e["ref"] for e in es})
    return mu, err, t, methods, refs, len(es)


def cosmicflows_tier():
    out = {}
    for sid in ("cosmicflows4_hosts", "cosmicflows3_hosts"):
        p = os.path.join(PARTS, f"{sid}.csv")
        if not os.path.exists(p):
            continue
        for _, r in pd.read_csv(p, dtype=str, keep_default_na=False).iterrows():
            m = re.search(r"nivel=(\d)", r["notes"])
            if m:
                out[r["sn_name"]] = min(out.get(r["sn_name"], 9), int(m.group(1)))
    return out


def main():
    d = raw_dir(SID)
    cf = cosmicflows_tier()
    tg = targets()
    methods_seen = set()
    rows, skipped = [], []
    cache = {}
    for _, s in tg.iterrows():
        h = s["host"]
        if not h:
            continue
        if h not in cache:
            safe = re.sub(r"[^A-Za-z0-9+-]", "_", h)
            p = fetch(URL.format(name=urllib.parse.quote_plus(h)), os.path.join(d, f"{safe}.html"))
            cache[h] = parse(p)
        ents = cache[h]
        methods_seen |= {e["method"] for e in ents}
        b = best(ents)
        if b is None:
            skipped.append((s["sn"], h, f"NED-D sin metodo de nivel 1-2 ({len(ents)} medidas)"))
            continue
        mu, err, t, methods, refs, n = b
        if s["sn"] in cf and cf[s["sn"]] <= t:
            skipped.append((s["sn"], h, f"Cosmicflows ya da nivel {cf[s['sn']]} (NED-D {t})"))
            continue
        dmu = mu - s["mu_hubble"] if math.isfinite(s["mu_hubble"]) else math.nan
        rows.append({
            "sn_name": s["sn"], "alt_names": f"SN {s['sn']}", "source_id": SID,
            "subclass": s["subclass"],
            "ra": s["ra"] if s["z_cmb_from_pos"] else "",
            "dec": s["dec"] if s["z_cmb_from_pos"] else "",
            "dist_mod": round(mu, 3), "dist_mod_err": round(err, 3) if math.isfinite(err) else "",
            "dist_method": "independent",
            "dist_ref": f"{'+'.join(methods)} (mediana de {n}); NED-D",
            "notes": (f"host={h} (PGC {int(s['pgc'])}); nivel={t}; mu-mu_Hubble(H0=70)={dmu:+.2f}; "
                      f"refs: {' '.join(refs)}"),
        })
        print(f"{s['sn']:7s} {h:12s} {'+'.join(methods):18s} n={n:2d} {mu:6.2f} {err:4.2f} "
              f"dmu={dmu:+.2f} (CF nivel {cf.get(s['sn'], '-')})")
    seen, uniq = set(), []
    for r in rows:
        if r["sn_name"] not in seen:
            seen.add(r["sn_name"])
            uniq.append(r)
    write_dist_part(uniq, SID)
    print("metodos en NED-D para estos hosts:", sorted(methods_seen))
    print("sin fila NED-D:")
    for k in skipped:
        print("  ", k)


if __name__ == "__main__":
    main()
