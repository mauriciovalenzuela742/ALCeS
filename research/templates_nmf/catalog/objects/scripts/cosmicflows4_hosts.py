"""Distancias independientes de Cosmicflows-4 (Tully+23) para las SN cercanas de los templates.

Fuente: VizieR J/ApJ/944/94 (arXiv:2209.11238). table2 = distancias de 55877 galaxias, con el
modulo de cada metodo "after registration to a common scale" (escala absoluta de TRGB, Cefeidas y
maser); groups = medias por grupo (DMzp, misma escala).

Objetivos y galaxias: _lowz_hosts.targets() (SN de las muestras con z_CMB < 0.01 y su host del
paper; PGC de HyperLEDA). El cruce con CF4 es por PGC.

Regla de eleccion (una distancia por SN, escrita aqui y en el .md):
  1. Nivel 1, medicion directa: Cefeidas, TRGB, maser. Nivel 2: SBF, SN Ia. Nivel 3: Tully-Fisher.
     Se toma el mejor nivel disponible y, dentro del nivel, el de menor error.
  2. No se usan DMsnII (puede venir de la misma SN), DMfp (plano fundamental, fuera de la lista
     del profesor) ni DM (combinacion de todos los metodos, incluye los anteriores).
  3. Si lo elegido es Tully-Fisher y el grupo de la galaxia en CF4 (Ngal >= 2) tiene DMzp que
     difiere en mas de 3 sigma (sigma = suma en cuadratura de ambos errores), se usa DMzp del
     grupo (Tully-Fisher de una galaxia casi de frente, por ejemplo).
  4. Si la galaxia no tiene ninguno de esos metodos, no hay fila (no se usa el grupo para esto,
     porque la media del grupo incluye las distancias por SN II de la propia galaxia).
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import raw_dir  # noqa: E402
from _lowz_hosts import targets, vizier_tsv, write_dist_part  # noqa: E402

SID = "cosmicflows4_hosts"
REF = "Cosmicflows-4 (Tully+23)"
T2_COLS = ("PGC,1PGC,Vcmb,DM,e_DM,DMsnIa,e_DMsnIa,DMtf,e_DMtf,DMfp,e_DMfp,DMsbf,e_DMsbf,"
           "DMsnII,e_DMsnII,DMtrgb,e_DMtrgb,DMceph,e_DMceph,DMmas,e_DMmas")
GR_COLS = "1PGC,Ngal,DMzp,e_DMzp,Vcmb"
METHODS = [  # (columna, nombre, nivel)
    ("DMceph", "Cefeidas", 1), ("DMtrgb", "TRGB", 1), ("DMmas", "maser", 1),
    ("DMsbf", "SBF", 2), ("DMsnIa", "SN Ia", 2), ("DMtf", "Tully-Fisher", 3),
]
TIER_LABEL = {1: "directa", 2: "SBF/SN Ia", 3: "Tully-Fisher", 4: "grupo"}


def fnum(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return math.nan


def choose(g, groups):
    """Devuelve (mu, err, metodo, nivel, otras) para una fila de table2."""
    cands = []
    for col, name, tier in METHODS:
        mu, err = fnum(g[col]), fnum(g["e_" + col])
        if math.isfinite(mu) and math.isfinite(err):
            cands.append((tier, err, mu, name))
    if not cands:
        return None
    cands.sort(key=lambda c: (c[0], c[1]))
    tier, err, mu, name = cands[0]
    others = "; ".join(f"{n} {m:.3f}+-{e:.2f}" for t, e, m, n in cands[1:])
    if tier == 3:
        gr = groups.get(g["1PGC"])
        if gr is not None and int(gr["Ngal"] or 0) >= 2:
            gmu, gerr = fnum(gr["DMzp"]), fnum(gr["e_DMzp"])
            if math.isfinite(gmu) and abs(mu - gmu) > 3.0 * math.hypot(err, gerr):
                others = f"TF propio {mu:.3f}+-{err:.2f} descartado (>3 sigma del grupo)" + (
                    "; " + others if others else "")
                return gmu, gerr, f"grupo CF4 1PGC {g['1PGC']} (Ngal={gr['Ngal']})", 4, others
    return mu, err, name, tier, others


def main():
    d = raw_dir(SID)
    t2 = vizier_tsv(f"-source=J/ApJ/944/94/table2&-out={T2_COLS}&-out.max=unlimited",
                    os.path.join(d, "cf4_table2.tsv"))
    gr = vizier_tsv(f"-source=J/ApJ/944/94/groups&-out={GR_COLS}&-out.max=unlimited",
                    os.path.join(d, "cf4_groups.tsv"))
    print(f"CF4 table2: {len(t2)} galaxias; groups: {len(gr)}")
    t2 = {r["PGC"]: r for _, r in t2.iterrows()}
    groups = {r["1PGC"]: r for _, r in gr.iterrows()}

    tg = targets()
    rows, missing = [], []
    for _, s in tg.iterrows():
        pgc = "" if s["pgc"] is None else str(int(s["pgc"]))
        g = t2.get(pgc)
        if g is None:
            missing.append((s["sn"], s["host"], pgc, "no esta en CF4 table2"))
            continue
        ch = choose(g, groups)
        if ch is None:
            missing.append((s["sn"], s["host"], pgc, "solo SN II / FP en CF4"))
            continue
        mu, err, name, tier, others = ch
        dmu = mu - s["mu_hubble"] if math.isfinite(s["mu_hubble"]) else math.nan
        note = (f"host={s['host']} (PGC {pgc}); nivel={tier} ({TIER_LABEL[tier]}); "
                f"mu-mu_Hubble(H0=70)={dmu:+.2f}" + (f"; otras CF4: {others}" if others else ""))
        rows.append({
            "sn_name": s["sn"], "alt_names": f"SN {s['sn']}", "source_id": SID,
            "subclass": s["subclass"],
            "ra": s["ra"] if s["z_cmb_from_pos"] else "",
            "dec": s["dec"] if s["z_cmb_from_pos"] else "",
            "dist_mod": round(mu, 3), "dist_mod_err": round(err, 3),
            "dist_method": "independent", "dist_ref": f"{name}; {REF}", "notes": note,
        })
        flag = "  <-- revisar (>1 mag)" if math.isfinite(dmu) and abs(dmu) > 1 else ""
        print(f"{s['sample']:9s} {s['sn']:7s} {s['host']:15s} {name:28s} {mu:7.3f} {err:5.2f}"
              f"  dmu={dmu:+.2f}{flag}")
    # Una SN que esta en dos muestras (CSP y CfA) da dos filas iguales: se deja una.
    seen, uniq = set(), []
    for r in rows:
        if r["sn_name"] not in seen:
            seen.add(r["sn_name"])
            uniq.append(r)
    write_dist_part(uniq, SID)
    print("sin distancia CF4:")
    for m in missing:
        print("  ", m)


if __name__ == "__main__":
    main()
