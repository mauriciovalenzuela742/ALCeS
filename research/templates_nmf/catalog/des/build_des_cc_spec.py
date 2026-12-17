"""CC espectroscópicas de DES-SN5YR (tarea A1, 2026-12-17). Escribe des_cc_spec.csv.

Uso:  python catalog/des/build_des_cc_spec.py

Lee la cabecera SMP de la liberación pública DES-SN5YR (Sánchez+24, arXiv:2406.05046;
github.com/des-science/DES-SN5YR, 0_DATA/DES-SN5YR_DES/DES-SN5YR_DES_HEAD.FITS.gz, ~3 MB) y
selecciona los eventos cuyo SNTYPE (tipo espectroscópico asignado por DES) es de colapso de núcleo,
según la tabla SNTYPE del README de la propia liberación. También guarda los SNI (sin H; DES no
distingue Ia de Ibc) y las SLSN, marcados en type_spec.

La cabecera no trae nombres DES (NAME_IAUC = UNKNOWN en todos): el nombre DES y la ATel de
clasificación se buscan por posición (2") en la tabla de Rochester (misma caché que el censo de
Ic-BL, catalog/objects/raw/icbl_census/). Sin coincidencia, name = DES5YR-<SNID>.

Columnas: name, ra, dec, z, z_src, type_spec, ref, has_phot.
- z = REDSHIFT_HELIO; z_src = host_specz si coincide con HOSTGAL_SPECZ (|dz|<1e-4), si no
  "redshift_helio (sin HOSTGAL_SPECZ)".
- ref = "DES-SN5YR SNID=<id>" y, si hay, la ATel de Rochester.
- has_phot = yes: todos los eventos del HEAD tienen curva SMP griz en el PHOT (NOBS en la nota de
  des_census.md); la cobertura cerca del pico no se verificó por objeto (el PHOT pesa 66 MB).
"""
import csv
import gzip
import html
import io
import math
import os
import re
import urllib.request

from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
NMF = os.path.abspath(os.path.join(HERE, "..", ".."))
RAW = os.path.join(NMF, "catalog", "objects", "raw", "des_sn5yr")
ROCH = os.path.join(NMF, "catalog", "objects", "raw", "icbl_census", "rochester_snredshiftall.html")
HEAD_URL = ("https://raw.githubusercontent.com/des-science/DES-SN5YR/main/0_DATA/"
            "DES-SN5YR_DES/DES-SN5YR_DES_HEAD.FITS.gz")
ROCH_URL = "https://www.rochesterastronomy.org/snimages/snredshiftall.html"
OUT = os.path.join(HERE, "des_cc_spec.csv")

# Tabla SNTYPE de DES-SN5YR_DES.README (solo los tipos de SN que no son Ia).
SNTYPE = {5: "SNI", 23: "SNIIb", 29: "SNII", 122: "SNIIn?", 129: "SNII?", 32: "SNIb",
          33: "SNIc", 39: "SNIbc", 139: "SNIbc?", 41: "SLSN-I", 66: "SLSN-II", 141: "SLSN-I?"}


def fetch(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for intento in range(3):  # GitHub corta a veces la conexión
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                b = r.read()
            break
        except OSError:
            if intento == 2:
                raise
    with open(path + ".part", "wb") as f:
        f.write(b)
    os.replace(path + ".part", path)
    return path


def sexa(ra, de):
    try:
        h, m, s = (float(x) for x in ra.split(":"))
        sg = -1 if de.strip().startswith("-") else 1
        d, dm, ds = (abs(float(x)) for x in de.split(":"))
        return 15 * (h + m / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600)
    except ValueError:
        return None


def rochester_des():
    t = open(fetch(ROCH_URL, ROCH), encoding="latin-1").read()
    out = []
    for row in re.finditer(r"<tr>(.*?)</tr>", t, re.S):
        d = [html.unescape(re.sub("<[^>]+>", "", x)).strip()
             for x in re.findall(r"<td[^>]*>(.*?)</td>", row.group(1), re.S)]
        if len(d) < 14 or not re.match(r"^DES1[3-8][A-Z]\d[a-z]+$", d[0]):
            continue
        p = sexa(d[3], d[4])
        if p:
            out.append((d[0], d[1], p[0], p[1], d[13]))
    return out


def sep_arcsec(a1, d1, a2, d2):
    c = math.cos(math.radians((d1 + d2) / 2))
    return 3600 * math.hypot((a1 - a2) * c, d1 - d2)


def main():
    path = fetch(HEAD_URL, os.path.join(RAW, "DES-SN5YR_DES_HEAD.FITS.gz"))
    with gzip.open(path, "rb") as g:
        t = fits.open(io.BytesIO(g.read()))[1].data
    roch = rochester_des()
    rows = []
    for r in t:
        st = int(r["SNTYPE"])
        if st not in SNTYPE:
            continue
        ra, dec = float(r["RA"]), float(r["DEC"])
        best = min(roch, key=lambda x: sep_arcsec(ra, dec, x[2], x[3]))
        hit = best if sep_arcsec(ra, dec, best[2], best[3]) < 2.0 else None
        z, zs = float(r["REDSHIFT_HELIO"]), float(r["HOSTGAL_SPECZ"])
        zsrc = "host_specz" if zs > 0 and abs(z - zs) < 1e-4 else "redshift_helio (sin HOSTGAL_SPECZ)"
        ref = f"DES-SN5YR SNID={str(r['SNID']).strip()}"
        if hit:
            ref += f"; Rochester {hit[1]} ({hit[4]})"
        rows.append({"name": hit[0] if hit else f"DES5YR-{str(r['SNID']).strip()}",
                     "ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "z": f"{z:.4f}", "z_src": zsrc,
                     "type_spec": SNTYPE[st], "ref": ref, "has_phot": "yes"})
    rows.sort(key=lambda d: (d["type_spec"], float(d["z"])))
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} filas -> {OUT}")


if __name__ == "__main__":
    main()
