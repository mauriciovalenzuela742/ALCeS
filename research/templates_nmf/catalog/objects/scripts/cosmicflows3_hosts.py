"""Distancias de Cosmicflows-3 (Tully+16) para SN cercanas cuyo host no tiene distancia en CF4.

Fuente: VizieR J/AJ/152/50/table3 (arXiv:1605.01765), una fila por galaxia: DM (media ponderada de
las fuentes de la galaxia), e_DM y r_Dist (codigos de las fuentes, definidos en la descripcion de
la tabla en el paper: C Cefeidas, T TRGB de HST, L TRGB de la literatura, M miscelanea de alta
calidad (RR Lyrae, rama horizontal, binaria eclipsante, maser), S SBF, N SN Ia, H Tully-Fisher
optico de CF2, I Tully-Fisher Spitzer 3.6 um, F plano fundamental de CF2, P plano fundamental 6dFGS).

Regla:
  - Solo SN de _lowz_hosts.targets() sin fila en objects/parts/cosmicflows4_hosts.csv (correr
    antes cosmicflows4_hosts.py). CF4 es la version nueva del mismo catalogo y tiene prioridad.
  - Se acepta DM si r_Dist no contiene F ni P (plano fundamental, fuera de la lista del profesor).
    CF3 no separa SN II, que no es un codigo de la tabla.
  - Nivel: 1 si hay C, T, L o M; 2 si hay S o N; 3 si solo H o I.
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import PARTS, raw_dir  # noqa: E402
from _lowz_hosts import targets, vizier_tsv, write_dist_part  # noqa: E402

SID = "cosmicflows3_hosts"
REF = "Cosmicflows-3 (Tully+16)"
COLS = "PGC,Name,Dist,r_Dist,o_Dist,DM,e_DM"
CODE_NAME = {"C": "Cefeidas", "T": "TRGB", "L": "TRGB lit.", "M": "misc.", "S": "SBF",
             "N": "SN Ia", "H": "TF optico", "I": "TF 3.6um", "F": "FP", "P": "FP 6dF"}


def tier(codes):
    if codes & set("CTLM"):
        return 1
    if codes & set("SN"):
        return 2
    return 3


def main():
    cf4 = pd.read_csv(os.path.join(PARTS, "cosmicflows4_hosts.csv"), dtype=str)
    have = set(cf4["sn_name"])
    d = raw_dir(SID)
    tg = targets()
    rows, missing = [], []
    for _, s in tg.iterrows():
        if s["sn"] in have or s["pgc"] is None:
            continue
        pgc = int(s["pgc"])
        t = vizier_tsv(f"-source=J/AJ/152/50/table3&PGC={pgc}&-out={COLS}",
                       os.path.join(d, f"cf3_pgc{pgc}.tsv"))
        if t.empty:
            missing.append((s["sn"], s["host"], pgc, "no esta en CF3"))
            continue
        g = t.iloc[0]
        codes = set(c.strip() for c in g["r_Dist"].split(",") if c.strip())
        if not codes or codes & set("FP"):
            missing.append((s["sn"], s["host"], pgc, f"CF3 con FP o sin codigo: {g['r_Dist']}"))
            continue
        mu, err = float(g["DM"]), float(g["e_DM"])
        lv = tier(codes)
        dmu = mu - s["mu_hubble"]
        meth = "media CF3 de " + "+".join(CODE_NAME[c] for c in sorted(codes))
        rows.append({
            "sn_name": s["sn"], "alt_names": f"SN {s['sn']}", "source_id": SID,
            "subclass": s["subclass"],
            "ra": s["ra"] if s["z_cmb_from_pos"] else "",
            "dec": s["dec"] if s["z_cmb_from_pos"] else "",
            "dist_mod": round(mu, 3), "dist_mod_err": round(err, 3),
            "dist_method": "independent", "dist_ref": f"{meth}; {REF}",
            "notes": (f"host={s['host']} (PGC {pgc}); nivel={lv}; r_Dist={g['r_Dist']}; "
                      f"mu-mu_Hubble(H0=70)={dmu:+.2f}"),
        })
        print(f"{s['sn']:7s} {s['host']:12s} {meth:40s} {mu:6.2f} {err:4.2f} dmu={dmu:+.2f}")
    seen, uniq = set(), []
    for r in rows:
        if r["sn_name"] not in seen:
            seen.add(r["sn_name"])
            uniq.append(r)
    write_dist_part(uniq, SID)
    print("sin distancia CF3:")
    for m in missing:
        print("  ", m)


if __name__ == "__main__":
    main()
