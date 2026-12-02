"""z espectroscópico del host (NED) para las Ic-BL de ZTF con z de dos decimales.

Uso (en el cluster: en Windows urllib no verifica el certificado de NED):
    python assemble/check_host_z.py [--radius 60] [--dz 0.02]

Por qué (2026-12-02): 31 de las 96 Ic-BL de ZTF tienen z con dos decimales (0.03, 0.05, ...),
típico de un ajuste de templates al espectro de la SN, con error ~0.01: a z = 0.03 eso es ~30% en
distancia (~0.7 mag). Si el host tiene z espectroscópico en NED, conviene usarlo.

Método: búsqueda en NED (TAP, tabla NEDTAP.objdir) de galaxias (prefphytype 'G') con z dentro de
`--radius` segundos de arco del SN. Candidato: la galaxia más cercana con |z_host − z_SN| ≤ `--dz`.
Se marca `confiable` si está a ≤ 30" y su z no es fotométrico (zflag de NED que no empieza con
'P'). La tabla es para revisar a mano: no cambia la muestra por sí sola.

Salida: `out/ztf_icbl/host_z_check.csv` (una fila por SN con z redondo) y todas las galaxias
encontradas en `host_z_candidates.csv`.
"""
import argparse
import io
import os
import time
import urllib.error
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TAP = "https://ned.ipac.caltech.edu/tap/sync"


def ned_cone(ra, dec, radius_arcsec):
    q = ("SELECT prefname, ra, dec, prefphytype, z, zunc, zflag, z_bibcode FROM NEDTAP.objdir "
         f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},"
         f"{radius_arcsec / 3600:.6f}))=1 AND z IS NOT NULL")
    url = TAP + "?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL",
                                              "FORMAT": "csv", "QUERY": q})
    req = urllib.request.Request(url, headers={"User-Agent": "templates-nmf"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as f:
                return pd.read_csv(io.StringIO(f.read().decode("utf-8", "replace")))
        except (urllib.error.URLError, TimeoutError):
            if attempt == 3:
                raise
            time.sleep(10 * (attempt + 1))
    return pd.DataFrame()


def sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", default=os.path.join(HERE, "out", "ztf_icbl", "sample.csv"))
    ap.add_argument("--radius", type=float, default=60.0)
    ap.add_argument("--dz", type=float, default=0.02)
    args = ap.parse_args(argv)
    s = pd.read_csv(args.sample, dtype={"sn": str})
    rnd = s[np.isclose(s["z_helio"] * 100, np.round(s["z_helio"] * 100), atol=1e-6)]
    rows, cands = [], []
    for o in rnd.itertuples():
        g = ned_cone(o.ra, o.dec, args.radius)
        time.sleep(1.0)
        r = {"sn": o.sn, "iau": o.iau, "z_sn": o.z_helio, "n_ned": len(g), "host": "",
             "z_host": np.nan, "zunc": np.nan, "zflag": "", "z_bibcode": "", "sep": np.nan,
             "confiable": False}
        if len(g):
            g = g.assign(sep=sep_arcsec(o.ra, o.dec, g["ra"], g["dec"]), sn=o.sn)
            cands.append(g)
            gal = g[(g["prefphytype"].astype(str).str.strip() == "G")
                    & ((g["z"] - o.z_helio).abs() <= args.dz)].sort_values("sep")
            if len(gal):
                b = gal.iloc[0]
                flag = str(b["zflag"]) if pd.notna(b["zflag"]) else ""
                r.update(host=b["prefname"], z_host=float(b["z"]), zunc=b["zunc"], zflag=flag,
                         z_bibcode=b["z_bibcode"], sep=float(b["sep"]),
                         confiable=bool(b["sep"] <= 30 and not flag.startswith("P")))
        rows.append(r)
        print(f"{o.sn} z={o.z_helio}: {r['host'] or '-'} z_host={r['z_host']} "
              f"sep={r['sep']:.1f}\" {r['zflag']}", flush=True)
    out = pd.DataFrame(rows)
    d = os.path.dirname(args.sample)
    out.to_csv(os.path.join(d, "host_z_check.csv"), index=False, float_format="%.6g")
    if cands:
        pd.concat(cands, ignore_index=True).to_csv(os.path.join(d, "host_z_candidates.csv"),
                                                   index=False, float_format="%.6g")
    ok = out[out["confiable"]]
    print(f"\n{len(out)} con z redondo; host con z no fotométrico a <= 30\": {len(ok)}; "
          f"|z_host - z_SN| mediana {np.nanmedian((ok['z_host'] - ok['z_sn']).abs()):.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
