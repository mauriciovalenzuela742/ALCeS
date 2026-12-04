"""Censo de SN Ic-BL públicas (clasificadas, hipernovas y SN-GRB). Escribe icbl_census.csv.

Uso:  python build_icbl_census.py [--offline]
Solo librería estándar (urllib). Caché: ../objects/raw/icbl_census/ (ignorada por git); borrar un archivo lo refresca.
--offline: no toca la red; usa solo la caché.

Pasos: 1) lee nuestra muestra; 2) lee/baja los catálogos con tipo Ic-BL; 3) une por nombre y por posición (2");
4) busca los tipos y z que dan BTS y Rochester para cada objeto (discrepancias); 5) asocia por posición con ALeRCE
(TAP_UPLOAD, 2") y baja en lotes las detecciones ZTF; 6) puente TNS de ALeRCE (solo objetos nuevos con fotometría
ZTF, en serie y con caché); 7) marca los usables y ordena. Las peticiones llevan solo posiciones o nombres públicos.
"""
import csv
import glob
import hashlib
import html
import io
import json
import math
import os
import re
import sqlite3
import statistics
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
NMF = os.path.abspath(os.path.join(HERE, "..", ".."))
RAW = os.path.join(NMF, "catalog", "objects", "raw", "icbl_census")
OUT = os.path.join(NMF, "assemble", "out")
UA = {"User-Agent": "astro-catalog-script/1.0"}
OFFLINE = "--offline" in sys.argv
VIZ = "https://vizier.idia.ac.za/viz-bin/asu-tsv"  # espejo; CDS devolvió "Page unavailable"
TAP = "https://tap.alerce.online/tap/sync"
STATUS = []  # fuentes que fallan
COLS = ("name_iau name_ztf other_names ra dec z z_source z_decimals z_quality type_text type_source class_conf "
        "grb_assoc in_sample sample_name alerce_oid alerce_ndet alerce_bands alerce_first_mjd alerce_last_mjd lsst_oid "
        "other_photometry spectra refs notes").split()


# ---------------------------------------------------------------- red
def http(url, data=None, headers=None, timeout=240):
    if OFFLINE:
        raise OSError("offline")
    for k in range(4):
        try:
            rq = urllib.request.Request(url, data=data, headers={**UA, **(headers or {})})
            with urllib.request.urlopen(rq, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (400, 401, 403, 404, 410):
                raise
            time.sleep(5 * 2 ** k)
        except OSError:
            time.sleep(5 * 2 ** k)
    raise OSError("sin respuesta: " + url[:120])


def cached(name, url, data=None, headers=None, check=None):
    p = os.path.join(RAW, name)
    if not os.path.exists(p):
        try:
            b = http(url, data, headers)
            if check and check not in b:
                raise OSError("respuesta inesperada")
        except Exception as e:  # noqa: BLE001  (una fuente caída no detiene el censo)
            STATUS.append(f"{name}: {e}")
            return None
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "wb") as f:
            f.write(b)
    with open(p, "rb") as f:
        return f.read()


def arxiv_tex(aid, member):
    """Fuente LaTeX de arXiv; guarda solo el .tex pedido (los tar completos son grandes)."""
    p = os.path.join(RAW, "arxiv", aid + "_" + os.path.basename(member))
    if not os.path.exists(p):
        try:
            b = http("https://arxiv.org/src/" + aid)
            time.sleep(4)
            t = tarfile.open(fileobj=io.BytesIO(b), mode="r:gz")
            m = [x for x in t.getmembers() if x.name.endswith(member)][0]
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "wb") as f:
                f.write(t.extractfile(m).read())
        except Exception as e:  # noqa: BLE001
            STATUS.append(f"arXiv:{aid}: {e}")
            return ""
    with open(p, encoding="utf8", errors="replace") as f:
        return f.read()


def vizier(cat):
    b = cached(cat.replace("/", "_") + ".tsv", f"{VIZ}?-source={cat}&-out.max=unlimited&-out.all", check=b"#Column")
    rows, head = [], None
    for ln in (b or b"").decode("utf8", "replace").splitlines():
        if ln.startswith("#") or not ln.strip():
            head = None if ln.startswith("#Table") else head
            continue
        c = [x.strip() for x in ln.split("\t")]
        if c[0] in ("recno", "_RAJ2000", "_RA"):
            head = c
        elif head and len(c) >= len(head) - 2 and c[0].isdigit():
            rows.append(dict(zip(head, c)))
    return rows


def rd(p):
    if not os.path.exists(p):
        return []
    with open(p, encoding="utf8") as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------- utilidades
def norm(n):
    n = re.sub(r"\s+", "", n or "").strip("$").replace("\\", "")
    m = re.match(r"^(?:SN|AT)?((?:18|19|20)\d\d)([A-Za-z]{1,5})$", n)
    if m:
        s = m.group(2)
        return "SN" + m.group(1) + (s.upper() if len(s) == 1 else s.lower())
    m = re.match(r"^i*PTF(\d\d[a-z]+)$", n, re.I)
    if m:
        return "PTF" + m.group(1).lower()
    m = re.match(r"^(ZTF\d\d)([a-zA-Z]{7})$", n)
    if m:
        return m.group(1) + m.group(2).lower()
    return n.upper() if n not in ("-", "n/a", "none") else ""


def sexa(ra, dec):
    """Grados decimales o None; acepta h m s con ':' , espacios o LaTeX."""
    clean = [re.sub(r"[{}$\\]|\^|text|ang", " ", s) for s in (ra, dec)]
    a, b = (re.findall(r"[\d.]+", s) for s in clean)
    try:
        if len(a) == 1:
            r, d = float(a[0]), float(b[0])
        else:
            r = 15 * sum(float(x) / 60 ** i for i, x in enumerate(a[:3]))
            d = sum(float(x) / 60 ** i for i, x in enumerate(b[:3]))
    except (ValueError, IndexError):
        return None, None
    if re.search("[-\u2212]", dec):
        d = -d
    return (round(r, 6), round(d, 6)) if r <= 360 and abs(d) <= 90 else (None, None)


def sep(a, b):
    dra = (a[0] - b[0] + 180) % 360 - 180
    return 3600 * math.hypot(dra * math.cos(math.radians(a[1])), a[1] - b[1])


def zclean(z):
    """z como texto, sin el relleno de ceros; '' si no es un número positivo."""
    z = re.sub(r"[{}$~<>]", "", str(z if z is not None else "")).strip()
    m = re.match(r"^\d*\.?\d+", z)
    if not m or not 0 < float(m.group()) < 12:
        return ""
    s = m.group()
    return s.rstrip("0").rstrip(".") if "." in s else s


def ndec(z):
    return len(z.split(".")[1]) if "." in z else 0


CLAIMS = []


def claim(src, names, typ="", ra=None, dec=None, z="", zq="unknown", grb="", phot="", spec="", ref="", note="",
          sample="", zsrc="", jd=None):
    names = [x.strip() for x in names if x and norm(x)]
    if names:
        CLAIMS.append(dict(src=src, names=names, typ=typ, ra=ra, dec=dec, z=zclean(z), zq=zq, grb=grb, phot=phot,
                           spec=spec, ref=ref, note=note, sample=sample, zsrc=zsrc or src, jd=jd))


# ---------------------------------------------------------------- 1. nuestra muestra
def load_sample():
    hostz = {r["sn"]: r for r in rd(os.path.join(NMF, "assemble", "ztf_icbl_host_z.csv"))}
    for d, lab in (("ztf_icbl", "ZTF BTS"), ("ptf_icbl", "(i)PTF Taddia+19"), ("cfa_sesn", "CfA"), ("csp_sesn", "CSP-I")):
        for r in rd(os.path.join(OUT, d, "sample.csv")):
            if "BL" not in r["type"] and d != "ptf_icbl":
                continue
            zq, zs = "unknown", "muestra " + lab
            if r["sn"] in hostz:
                zq, zs = "host_lines", "muestra; " + hostz[r["sn"]]["z_ref"]
            elif d == "ptf_icbl":
                zq = "sn_fit" if r["z_snid"] == "True" else "host_lines"
            nm = r["sn"] if d in ("ztf_icbl", "ptf_icbl") else "SN" + r["sn"]
            claim("muestra " + lab, [nm, r.get("iau", "")], r["type"], float(r["ra"]), float(r["dec"]), r["z_helio"],
                  zq, sample=r["sn"], zsrc=zs, grb="si" if r.get("grb") == "True" else "",
                  ref={"ptf_icbl": "arXiv:1811.09544", "cfa_sesn": "arXiv:1405.1428", "csp_sesn": "arXiv:1707.07616"}.get(d, ""))


# ---------------------------------------------------------------- 2. fuentes
def load_bts():
    b = cached("bts_trans.csv", "https://sites.astro.caltech.edu/ztf/bts/explorer.php?f=s&subsample=trans&format=csv"
               "&showra=y&showdec=y&showz=y&showpeakmag=y", check=b"ZTFID")
    look = {}
    for r in csv.DictReader(io.StringIO((b or b"").decode().strip())):
        if not (r["ZTFID"] or "").startswith("ZTF"):
            continue
        look[norm(r["ZTFID"])] = r
        if norm(r["IAUID"]):
            look[norm(r["IAUID"])] = r
        if "Ic-BL" in (r["type"] or ""):
            ra, de = sexa(r["RA"], r["Dec"])
            claim("ZTF BTS", [r["ZTFID"], r["IAUID"]], r["type"], ra, de, r["redshift"], ref="arXiv:2009.01242")
    return look


def load_rochester():
    b = cached("rochester_snredshiftall.html", "https://www.rochesterastronomy.org/snimages/snredshiftall.html",
               check=b"<th>SN</th>")
    look = {}
    for row in re.finditer(r"<tr>(.*?)</tr>", (b or b"").decode("latin1"), re.S):
        d = [html.unescape(re.sub("<[^>]+>", "", x)).strip(" \x07\n")
             for x in re.findall(r"<td[^>]*>(.*?)</td>", row.group(1), re.S)]
        if len(d) < 16:
            continue
        aka = [x.strip() for x in d[15].split(",") if norm(x)]
        ra, de = sexa(d[3], d[4])
        jd = float(d[6]) if re.match(r"^\d+\.?\d*$", d[6]) else None
        rec = (d[0], d[1], d[2], ra, de, zclean(d[11]), zclean(d[12]), aka, jd)
        for k in [norm(d[0])] + [norm(x) for x in aka]:
            look.setdefault(k, rec)
        if re.search("BL", d[1], re.I):
            claim("Rochester", [d[0]] + aka, d[1], ra, de, rec[5], jd=jd, ref="rochesterastronomy.org")
    return look


def load_osc():
    b = cached("osc_catalog_min.json", "https://sne.space/astrocats/astrocats/supernovae/output/catalog.min.json",
               check=b"claimedtype")
    rx = re.compile(r"^(Ic[ -/]?.*BL|.*BL-Ic|Ic-hyp|.*c-BL)$", re.I)
    for e in json.loads(b) if b else []:
        ty = [t["value"] for t in e.get("claimedtype", [])]
        if not any(rx.match(t) for t in ty):
            continue
        al = [a["value"] for a in e.get("alias", [])]
        ra, de = sexa(e["ra"][0]["value"], e["dec"][0]["value"]) if e.get("ra") and e.get("dec") else (None, None)
        best = max(e.get("redshift") or [{}], key=lambda x: min(4, ndec(zclean(x.get("value", "")))))
        pl = (e.get("photolink") or "").split(",")
        ph = ""
        if pl[0].isdigit():
            ph = "OSC: %s puntos (%s)%s" % (pl[0], e.get("instruments", "bandas no indicadas"),
                                            ", fase %s a %s d" % (pl[1], pl[2]) if len(pl) == 3 else "")
        sl = (e.get("spectralink") or "").split(",")
        claim("OSC", [e["name"]] + [a for a in al if not re.match(r"(GRB|XRF|Trigger)", a)], " | ".join(ty), ra, de,
              best.get("value", ""), "host_lines" if best.get("kind") == "host" else "unknown",
              grb=next((a for a in al if re.match(r"(GRB|XRF)", a)), ""), phot=ph,
              spec="OSC: %s" % sl[0] if sl[0].isdigit() else "", ref="arXiv:1605.01054")


def load_wiserep():
    """Metadatos ya en caché local (raw/wiserep_icbl/meta, bajados antes por build_wiserep_icbl.py); sin red ni key."""
    ob = defaultdict(list)
    for f in sorted(glob.glob(os.path.join(NMF, "catalog", "objects", "raw", "wiserep_icbl", "meta", "*.zip"))):
        z = zipfile.ZipFile(f)
        for n in z.namelist():
            for r in json.load(z.open(n)):
                ob[r["objid"]].append(r)
    for rs in ob.values():
        r = rs[0]
        nm = [("SN" + r["iauname"]) if r.get("iauname") else ""] + re.split(r"[,;]\s*", r.get("internal_names") or "")
        nm.append(r.get("obj_rep_internal_name") or "")
        tel = Counter((x.get("tel_inst") or "?") for x in rs)
        claim("WISeREP", nm, r["obj_type_name"], r["ra"], r["decl"], r["redshift"],
              spec="WISeREP: %d (%s)" % (len(rs), "; ".join(k for k, _ in tel.most_common(3))), ref="WISeREP")


def load_gaia():
    b = cached("gaia.csv", "http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv", check=b"#Name")
    for r in csv.reader(io.StringIO((b or b"").decode("utf8", "replace")), skipinitialspace=True):
        if len(r) > 10 and re.search(r"\bIc[- ]?BL\b(?! Lac)", r[7] + " " + r[9], re.I):
            claim("Gaia Alerts", [r[0], r[10]], r[7] if "BL" in r[7] else r[9], float(r[2]), float(r[3]),
                  phot="Gaia Alerts G (%s)" % r[0], ref="gsaweb.ast.cam.ac.uk/alerts")


def load_fink():
    b = cached("fink_ztf_icbl.csv", "https://api.ztf.fink-portal.org/api/v1/latests",
               json.dumps({"class": "(TNS) SN Ic-BL", "n": 10000, "columns": "i:objectId,i:ra,i:dec,d:tns,i:jd",
                           "output-format": "csv"}).encode(), {"Content-Type": "application/json"}, b"objectId")
    g = defaultdict(list)
    for r in csv.DictReader(io.StringIO((b or b"").decode().strip())):
        g[r["i:objectId"]].append(r)
    for k, v in g.items():
        claim("Fink (TNS)", [k], "SN Ic-BL", statistics.median(float(x["i:ra"]) for x in v),
              statistics.median(float(x["i:dec"]) for x in v), ref="api.ztf.fink-portal.org")


def load_sousa():
    b = cached("sousa.html", "https://pbrown801.github.io/SOUSA/", check=b"Swift")
    for blk in re.split(r"<b>", (b or b"").decode("latin1"))[1:]:
        tx = re.sub(r"\s+", " ", html.unescape(re.sub("<[^>]+>", " ", blk)))
        if re.search(r"Ic-?BL", tx[:400], re.I):
            nm = re.sub(r"\s", "", html.unescape(re.sub("<[^>]+>", "", blk.split("</b>")[0])))
            f = re.search(r'href="(data/[^"]+\.dat)"', blk)
            m = re.search(r"\b(0\.\d+)\b", tx[:200])
            claim("SOUSA", re.split(r"[/,(]", nm), "Ic-BL", z=m.group(1) if m else "",
                  phot="SOUSA UVOT (%s)" % f.group(1) if f else "SOUSA UVOT (sin archivo enlazado)", ref="SOUSA")


def load_grbsn():
    b = cached("mb.db", "https://raw.githubusercontent.com/GabrielF98/GRBSNWebtool/master/Webtool/static/Masterbase.db",
               check=b"SQLite")
    tr = cached("grbsn_tree.json", "https://api.github.com/repos/GabrielF98/GRBSNWebtool/git/trees/master?recursive=1",
                check=b"tree")
    files = defaultdict(Counter)
    for x in json.loads(tr)["tree"] if tr else []:
        p = x["path"].split("/")
        if "SourceData" in p and x["type"] == "blob" and len(p) == 5:
            kind = "spec" if "Spectra" in p[4] else "tab" if p[4].endswith((".txt", ".csv")) else "otro"
            files[p[3]][kind] += 1
    nosn = []
    if b:
        c = sqlite3.connect(os.path.join(RAW, "mb.db"))
        for g, s, ty, zs in c.execute("select GRB,SNe,group_concat(distinct SNType),group_concat(distinct z) "
                                      "from SQLDataGRBSNe group by GRB,SNe"):
            if not s or not ty or "BL" not in ty:
                nosn.append("%s/%s/%s" % (g, s, ty))
                continue
            d = next((k for k in files if s.replace("AT", "").replace("iPTF", "") in k), "")
            claim("GRBSN webtool", [s], ty, z=max((zs or "").split(","), key=ndec), grb="GRB " + g if g else "",
                  ref="GRBSN webtool",
                  phot="GRBSN webtool: %d tablas (opt/X/radio)" % files[d]["tab"] if files[d]["tab"] else "",
                  spec="GRBSN webtool: %d archivos" % files[d]["spec"] if files[d]["spec"] else "")
        c.close()
    b = cached("dong25_table1.txt", "https://raw.githubusercontent.com/xxxfei710/Dong2025-GRBSN-Tables/HEAD/Table1.txt",
               check=b"GRB")
    for ln in (b or b"").decode("utf8", "replace").splitlines():
        c = ln.split("&")
        s = c[1].strip() if len(c) > 3 else ""
        if re.match(r"^(AT|SN|iPTF)?\s?\d{2,4}[a-zA-Z]", s) and "2011kl" not in s:
            claim("Dong+25 (SN-GRB)", [s], "SN-GRB (sin subtipo en la tabla)", z=c[2], grb="GRB " + c[0].strip(),
                  ref="doi:10.3847/1538-4357/ae04e7")
    return nosn


def tex_rows(tex):
    for ln in tex.splitlines():
        if "&" in ln and not ln.lstrip().startswith("%"):
            yield [re.sub(r"\\footnote.*|\\tablefoot.*|\\tablenotemark.*|\\citet?\{.*?\}", "", x).strip(" \\{}\t")
                   for x in ln.split("&")]


def load_papers():
    for c in tex_rows(arxiv_tex("2408.14586", "main.tex")):
        if len(c) == 7 and re.match(r"ZTF\d\d[a-z]{7}$", c[0]) and ":" in c[2]:
            if norm(c[1]) == "SN2018gep":  # fila con RA, Dec y z de SN 2018etk (ver icbl_census.md)
                claim("Srinivasaragavan+24", [c[0], c[1]], "SN Ic-BL", ref="arXiv:2408.14586",
                      note="2408.14586 tabla 1: esa fila trae RA/Dec y z (0.0442) de SN 2018etk; no se usan")
                continue
            ra, de = sexa(c[2], c[3])
            claim("Srinivasaragavan+24", [c[0], c[1]], "SN Ic-BL", ra, de, c[4], ref="arXiv:2408.14586")
    for c in tex_rows(arxiv_tex("2302.09226", "main.tex")):
        if len(c) >= 8 and re.match(r"\d{4}[a-z]+$", c[0]) and c[1].startswith("ZTF"):
            ra, de = sexa(c[3], c[4])
            claim("Anand+24", [c[1], "SN" + c[0]], c[2].replace("*", ""), ra, de, c[5], ref="arXiv:2302.09226")
    tx = arxiv_tex("2210.09536", "main.tex").replace("$-$", "-")
    for m in re.finditer(r"^(\d{4}[a-z]+) \((\d\d[a-z]{7})\)\s*&\s*([\d:.]+) ([+-][\d:.]+)\s*&\s*([\d.]+)", tx, re.M):
        ra, de = sexa(m[3], m[4])
        claim("Corsi+23", ["ZTF" + m[2], "SN" + m[1]], "SN Ic-BL", ra, de, m[5], ref="arXiv:2210.09536")
    tx = arxiv_tex("2512.08822", "main.tex").replace("$", "")
    for m in re.finditer(r"^(\d{4}[a-z]+)\s*& (ZTF\w+)\s*&\s*[\d.]+ & ([\d:.]+) ([+-][\d:.]+) & ([\d.]+) & [\d.]+\s*& (\S+)",
                         tx, re.M):
        ra, de = sexa(m[3], m[4])
        if "BL" in m[6]:
            claim("2512.08822", [m[2], "SN" + m[1]], "SN Ic-BL", ra, de, m[5], ref="arXiv:2512.08822")
    for m in re.finditer(r"^(\d\d[a-z]+)(?:\\tablenotemark\{\w\})?\s*&\s*([\d:.]+) ([+-][\d:.]+)\s*&\s*[\d.]+"
                         r"(?:\\tablenotemark\{\w\})?\s*&\s*([\d.]+)", arxiv_tex("1512.01303", "CORS0713_r2.tex"), re.M):
        ra, de = sexa(m[2], m[3])
        claim("Corsi+16", ["PTF" + m[1]], "BL-Ic", ra, de, m[4], ref="arXiv:1512.01303")
    for c in tex_rows(arxiv_tex("2411.11503", "sampletable_lite.tex")):
        if len(c) >= 7 and re.match(r"(GRB\d|SN\d|\d{4}|i?PTF|LSQ|OGLE)", c[0]):
            ty = re.sub(r"\\tablefootmark.*", "", c[1]).strip(" {}")
            g, s = c[0].split("-", 1) if c[0].startswith("GRB") else ("", c[0])
            claim("Finneran+25", [s], "GRB-SN (Ic-BL)" if ty == "GRB-SN" else ty, z=c[2],
                  grb=g.replace("GRB", "GRB ") or ("si (segun Finneran+25)" if ty == "GRB-SN" else ""),
                  ref="arXiv:2411.11503", spec="Finneran+25: %s" % c[5])
    for c in tex_rows(arxiv_tex("1812.03716", "SESNe.v4.tex")):
        if len(c) >= 9 and re.match(r"Ic-[34]", c[1]):
            ra, de = sexa(c[2], c[3])
            claim("Prentice+19", ["SN" + re.sub(r"\W.*", "", c[0])], c[1] + " (= Ic-BL sin GRB)", ra, de, c[5],
                  ref="arXiv:1812.03716", phot="Prentice+19 (tabla de fotometria)", spec="Prentice+19")
    for c in tex_rows(arxiv_tex("2603.12604", "aa58301-25.tex")):
        if len(c) >= 8 and c[3] == "Ic-BL" and c[0].startswith("SN"):
            ra, de = sexa(c[1], c[2])
            claim("THU (Xiang+26)", [c[0]], c[3], ra, de, c[4], ref="arXiv:2603.12604", spec="THU: VizieR J/A+A/708/A267")
    for c in tex_rows(arxiv_tex("1408.4084", "SDSS_LEcorr_twocol.tex")):
        if len(c) >= 9 and c[3] == "Ic-BL":
            ra, de = sexa(c[1], c[2])
            claim("SDSS-II (Taddia+15)", ["SDSS-II-" + c[0]] if c[0].isdigit() else ["SN" + c[0]], c[3], ra, de, c[4],
                  ref="arXiv:1408.4084", phot="SDSS-II ugriz (Taddia+15)")
    for c in tex_rows(arxiv_tex("1206.2643", "arxiv.tex")):
        if len(c) >= 6 and c[1] == "Ic-BL":
            claim("Sanders+12", [c[0] if c[0].startswith("PTF") else "SN" + c[0]], c[1], z=c[3], ref="arXiv:1206.2643")
    for r in vizier("J/ApJ/832/108"):
        if "Name" in r and "bl" in r.get("Type", "").lower():
            nm = [x.strip() for x in re.split(r"[/()]", r["Name"])]
            isg = [x for x in nm if x.startswith(("GRB", "XRF"))]
            claim("Modjaz+16", [x for x in nm if x not in isg], r["Type"], z=r.get("z", ""), grb=isg[0] if isg else "",
                  ref="arXiv:1509.07124", spec="Modjaz+16: %s" % r.get("Nv", ""))
    for r in vizier("J/MNRAS/482/1545"):
        if "Host" in r and "BL" in r["Type"]:
            claim("Shivvers+19", [r["Name"]], r["Type"], z=r["z"], ref="arXiv:1810.03650", spec="Berkeley: %s" % r.get("Nspectra", ""))
    for r in vizier("J/ApJS/266/9"):
        v = list(r.values())
        if any("Ic-BL" in x for x in v):
            claim("YSE DR1", ["SN" + v[1]], next(x for x in v if "Ic-BL" in x), float(v[2]), float(v[3]), v[5],
                  ref="VizieR J/ApJS/266/9", phot="YSE DR1")
    for r in rd(os.path.join(NMF, "catalog", "objects", "merged.csv")):
        if r["subclass"] == "Ic-BL" or "Ic-BL" in r["type_conflict"]:
            claim("catálogo (merged.csv)", [r["name"]],
                  "%s (conflicto %s)" % (r["subclass"], r["type_conflict"]) if r["type_conflict"] else "Ic-BL", z=r["z"])


# Tablas de fotometría por objeto (título del catálogo de VizieR verificado) y datos de papers
VIZ_PHOT = {"SN2018gep": "VizieR J/ApJ/887/169 (Ho+19) y J/ApJ/915/121 (Pritchard+21)",
            "SN2018bvw": "VizieR J/ApJ/893/132 (Ho+20)", "SN2020bvc": "VizieR J/ApJ/902/86 (Ho+20) y J/ApJ/908/232 (Rho+21)",
            "SN2022xxf": "VizieR J/A+A/678/A209", "SN2020lao": "VizieR J/A+A/708/A305 (Stritzinger+26)",
            "SN2003jd": "VizieR J/MNRAS/383/1485 (Valenti+08, BVRI)", "SN2009bb": "VizieR J/ApJ/728/14 (Pignata+11)",
            "SN2016coi": "VizieR J/ApJ/883/147 (Terreran+19)", "SN2018fip": "VizieR J/A+A/708/A60 (Rossi+26)",
            "SN2019jrj": "VizieR J/A+A/659/A39 (Melandri+22)"}
LIT = [("SN2018gep", "0.03154", "host_lines", "arXiv:1904.11009", "Ho+19: z de lineas angostas del host", "", ""),
       ("SN2026fgk", "0.153", "unknown", "arXiv:2605.18973", "titulo del paper: SN-GRB a z=0.153", "SN-GRB (subtipo no leido)", "GRB 260310A"),
       ("SN2024aihh", "1.67", "unknown", "arXiv:2512.11572", "titulo: SN de EP240801a, z=1.67", "SN asociada a EP (subtipo no leido)", "EP240801a"),
       ("SN2025fhm", "", "unknown", "arXiv:2606.06213", "SN asociada a EP250304a", "SN asociada a EP (subtipo no leido)", "EP250304a"),
       ("SN2025wkm", "", "unknown", "arXiv:2512.10239", "titulo: XRF-SN EP250827b", "", "EP250827b"),
       ("SN2024aiiq", "", "unknown", "arXiv:2604.20346", "titulo: Ic-BL de XRF 241001A", "SN Ic-BL", "XRF 241001A"),
       ("SN2020wgz", "", "unknown", "arXiv:2408.14586", "el paper dice que puede ser SLSN; BTS ya no la lista", "Ic-BL/SLSN?", ""),
       ("SN2025kg", "", "unknown", "arXiv:2504.08889", "titulo: Ic-BL de EP250108a", "SN Ic-BL", "EP250108a"),
       ("SN2026gzf", "", "unknown", "arXiv:2606.09992", "titulo: Ic-BL de EP260321a", "SN Ic-BL", "EP260321a"),
       ("SN2023pel", "", "unknown", "arXiv:2310.14397", "titulo: Ic-BL de GRB 230812B", "SN Ic-BL", "GRB 230812B")]


# ---------------------------------------------------------------- 3. unión
def merge():
    par = list(range(len(CLAIMS)))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i

    by = {}
    for i, c in enumerate(CLAIMS):
        for n in c["names"]:
            k = norm(n)
            if k in by:
                par[find(i)] = find(by[k])
            else:
                by[k] = i
    pos = sorted((c["ra"], c["dec"], i) for i, c in enumerate(CLAIMS) if c["ra"] is not None)
    near = []
    for a in range(len(pos)):
        for b in range(a + 1, len(pos)):
            if pos[b][0] - pos[a][0] > 0.05:
                break
            s = sep(pos[a], pos[b])
            ia, ib = find(pos[a][2]), find(pos[b][2])
            if s <= 2 and ia != ib:
                par[ia] = ib
            elif s <= 15:
                near.append((pos[a][2], pos[b][2], s))
    g = defaultdict(list)
    for i, c in enumerate(CLAIMS):
        g[find(i)].append(c)
    nn = {}
    for a, b, s in near:
        fa, fb = sorted((find(a), find(b)))
        if fa != fb:
            nn[fa, fb] = min(s, nn.get((fa, fb), 99))
    return list(g.values()), [(g[a][0]["names"][0], g[b][0]["names"][0], round(s, 1)) for (a, b), s in nn.items()]


# ---------------------------------------------------------------- 5-6. ALeRCE
def tap(q, uploads=None, tag=""):
    key = hashlib.md5((q + json.dumps(uploads or "")).encode()).hexdigest()[:12]
    p = f"tap/{tag}_{key}.csv"
    flds = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "2000000", "QUERY": q}
    bd = "----census"
    parts = []
    for nm, rows in (uploads or {}).items():
        vot = ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>'
               '<FIELD name="src" datatype="int"/><FIELD name="ra" datatype="double"/><FIELD name="dec" datatype="double"/>'
               "<DATA><TABLEDATA>" + "".join("<TR>" + "".join(f"<TD>{v}</TD>" for v in r) + "</TR>" for r in rows)
               + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")
        flds["UPLOAD"] = f"{nm},param:{nm}"
        parts.append(f'--{bd}\r\nContent-Disposition: form-data; name="{nm}"; filename="{nm}.xml"\r\n'
                     f"Content-Type: application/x-votable+xml\r\n\r\n{vot}\r\n")
    body = "".join(f'--{bd}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in flds.items())
    body += "".join(parts) + f"--{bd}--\r\n"
    b = cached(p, TAP, body.encode(), {"Content-Type": "multipart/form-data; boundary=" + bd})
    if b is None:
        return []
    if b.lstrip().startswith(b"<"):  # los errores llegan como VOTable
        os.remove(os.path.join(RAW, p))
        STATUS.append("TAP: " + re.sub(r"<[^>]+>|\s+", " ", b.decode()[:1500])[:300])
        return []
    return list(csv.DictReader(io.StringIO(b.decode())))


def oid_to_ztf(oid):
    v = int(oid) & ((1 << 55) - 1)
    y, s = (v // 26 ** 7) % 100, v % 26 ** 7
    name = ""
    for i in range(6, -1, -1):
        name += chr(s // 26 ** i + 97)
        s %= 26 ** i
    return f"ZTF{y:02d}{name}"


def tns_bridge(ra, dec):
    p = "tns/%.5f_%.5f.html" % (ra, dec)
    new = not os.path.exists(os.path.join(RAW, p))
    b = cached(p, f"https://api.alerce.online/v2/object_details/htmx/tns/?ra={ra:.5f}&dec={dec:.5f}")
    if new and not OFFLINE:
        time.sleep(0.7)
    t = (b or b"").decode("utf8", "replace")

    def g(k):
        m = re.search(r'id="%s"[^>]*>([^<]*)<' % k, t)
        return m.group(1).strip() if m else ""
    return g("type"), g("name"), g("redshift")


SPECIAL = {"SN2022xzc", "SN2025fxk", "SN2023wtq", "SN2024aeiw", "SN2025wfz", "SN2018gep"}
PRI = ["muestra", "ZTF BTS", "Srinivasaragavan", "Anand", "Corsi+23", "2512", "Rochester", "Gaia", "Fink", "WISeREP", "YSE", "OSC"]
ZPRI = ["muestra", "arXiv", "SDSS-II", "Srini", "Anand", "ZTF BTS", "TNS", "Roch", "WISe"]


def is_bl(t):
    return bool(re.search(r"Ic.{0,9}BL|BL-Ic|c-BL|hyp", t, re.I)) or any(x in t for x in ("SN-GRB", "GRB-SN", "asociada a EP", "= Ic-BL"))


def lightcurve(r, det, bands):
    """Detecciones ZTF positivas en [-30,+200] d del descubrimiento (para no mezclar otras épocas del mismo oid)."""
    pts = sorted((float(x["mjd"]), bands.get(("0", x["band"]), x["band"]), float(x["magpsf"])) for o in r["zobj"]
                 for x in det[o["oid"]] if x["magpsf"] and not x["isdiffpos"].startswith(("-", "f", "0", "F")))
    if r["jd"]:
        pts = [p for p in pts if -30 <= p[0] - (r["jd"] - 2400000.5) <= 200]
    if not pts:
        return None
    cb = Counter(p[1] for p in pts)
    pk = {}
    for b in cb:
        bp = [p for p in pts if p[1] == b]
        tp = min(bp, key=lambda p: p[2])
        pk[b] = (tp[0], sum(p[0] < tp[0] - 1 for p in bp), len(bp), tp[2])
    bb = max(pk, key=lambda b: pk[b][2])
    return dict(n=len(pts), bands="; ".join(f"{b}:{n}" for b, n in sorted(cb.items())), pre=max(v[1] for v in pk.values()),
                peak=pk[bb][3], span=pts[-1][0] - pts[0][0], bb=bb, tpk=pk[bb][0] - pts[0][0])


def ned_hosts(ra, dec, rad=20):
    """Objetos de NED con z a <=rad arcsec (sin contar la propia SN): (nombre, z, zflag, separación)."""
    q = ("SELECT prefname,ra,dec,z,zflag FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000',ra,dec),"
         "CIRCLE('J2000',%.5f,%.5f,%.5f))=1 AND z IS NOT NULL" % (ra, dec, rad / 3600))
    u = "https://ned.ipac.caltech.edu/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=" + urllib.parse.quote(q)
    b = cached("ned/%.5f_%.5f.csv" % (ra, dec), u, check=b"prefname")
    out = []
    for x in csv.DictReader(io.StringIO((b or b"").decode("utf8", "replace"))):
        own = re.match(r"(SN|AT|SNe|GRB)\b|(SN|AT|ZTF|ATLAS|PS1?|Gaia|GOTO|BGEM|WFST|i?PTF)-?\s?\d\d", x["prefname"])
        if x["z"] and not own and zclean("%.6f" % float(x["z"])):
            out.append((x["prefname"], zclean("%.6f" % float(x["z"])), x["zflag"], sep((float(x["ra"]), float(x["dec"])), (ra, dec))))
    return sorted(out, key=lambda x: x[3])


def osc_lc(name):
    """Detecciones ópticas del JSON del Open Supernova Catalog en GitHub: (n, n pre-máximo, texto de bandas)."""
    y = re.match(r"SN(\d{4})", name)
    y = int(y[1]) if y else {"PTF": 2012}.get(name[:3], 0)
    rep = next((t for a, b, t in ((1990, 1999, "1990-1999"), (2000, 2004, "2000-2004"), (2005, 2009, "2005-2009"),
                                  (2010, 2014, "2010-2014"), (2015, 2019, "2015-2019")) if a <= y <= b), None)
    if not rep:
        return None
    b = cached("osc/%s.json" % name.replace("/", "_"), "https://raw.githubusercontent.com/astrocatalogs/sne-%s/master/%s.json"
               % (rep, urllib.parse.quote(name.replace("/", "_"))), check=b"schema")
    if not b:
        return None
    pts = []
    for x in next(iter(json.loads(b).values())).get("photometry", []):
        if "magnitude" in x and not x.get("upperlimit") and not isinstance(x.get("time"), list) and x.get("band", "") not in ("C", "", "W2", "M2"):
            try:
                pts.append((float(x["time"]), x["band"], float(x["magnitude"])))
            except (ValueError, KeyError):
                pass
    if not pts:
        return 0, 0, ""
    top = Counter(p[1] for p in pts).most_common(1)[0][0]
    tm = min((p for p in pts if p[1] == top), key=lambda p: p[2])[0]
    pts = [p for p in pts if -40 < p[0] - tm < 150]  # ventana: evita años de detecciones del núcleo
    cb = Counter(p[1] for p in pts)
    pre = 0
    for b in cb:
        bp = [p for p in pts if p[1] == b]
        tp = min(bp, key=lambda p: p[2])[0]
        pre = max(pre, len({int(p[0]) for p in bp if -40 < p[0] - tp < -1}))
    return len(pts), pre, "; ".join("%s:%d" % x for x in cb.most_common(8))


PAPERS = ("Modjaz+16", "Finneran+25", "Shivvers+19", "GRBSN", "Prentice", "THU", "SDSS-II", "Corsi", "muestra", "Srinivas", "Sanders")


def build_row(r, det, bands, fp, lb):
    g, notes, rl, bl = r["g"], [], r["rl"], r["bl"]
    lc, mm = None, None
    if r["zobj"]:
        mm = max(r["zobj"], key=lambda x: int(x["n_det"]))
        lc = lightcurve(r, det, bands)
        if lc:
            notes.append("ZTF en ALeRCE, ventana [-30,+200] d: %d detecciones, %d pre-maximo, pico %s=%.2f a +%.0f d de la primera, "
                         "duracion %.0f d; forzada (todo el oid): %d" % (lc["n"], lc["pre"], lc["bb"], lc["peak"], lc["tpk"], lc["span"], fp[mm["oid"]]))
        else:
            notes.append("ALeRCE: las detecciones ZTF de esta posicion caen fuera de la ventana de la SN")
        if len(r["zobj"]) > 1:
            notes.append("otros oid ZTF a <=2 arcsec: " + ", ".join(oid_to_ztf(o["oid"]) for o in r["zobj"] if o is not mm))
    # tipos
    types, srcs, why = [], [], []
    for c in g:
        if c["typ"] and not c["src"].startswith(("muestra", "catálogo")):
            types.append("%s: %s" % (c["src"], c["typ"]))
            srcs.append(c["src"])
    if not types:
        types, srcs = (["%s: %s" % (c["src"], c["typ"]) for c in g if c["typ"]], [c["src"] for c in g if c["typ"]])
    types, srcs = list(dict.fromkeys(types)), list(dict.fromkeys(srcs))
    for c in g:
        if re.search(r"\?|/(?!c)|SLSN|FBOT|IIn|IIb", c["typ"]) or (c["src"] == "OSC" and re.search(r"Ia|\bII\b|Star", c["typ"])):
            why.append("%s: %s" % (c["src"], c["typ"]))
    if all("SN-GRB" in c["typ"] or "asociada a EP" in c["typ"] for c in g if c["typ"] and is_bl(c["typ"])):
        why.append("solo figura como SN de GRB/EP, sin subtipo")
    if bl and "BL" not in bl["type"]:
        why.append("BTS: " + bl["type"])
    if rl and rl[1] and not re.search("BL", rl[1], re.I) and rl[1] not in ("unk", "none", "n/a"):
        generic = rl[1] in ("Ic", "Ic-pec", "Ib/c", "Ib/c-pec", "Ib", "I-pec", "Ic?", "I")
        if generic and any(c["src"].startswith(PAPERS) and c["typ"] and is_bl(c["typ"]) for c in g):
            notes.append("Rochester: %s (generico; un paper da Ic-BL)" % rl[1])
        else:
            why.append("Rochester: " + rl[1])
    if r["ra"] is not None and (r["iau"] in SPECIAL or (not r["sample"] and lc and lc["n"] >= 5)):
        ty, nm, tz = tns_bridge(r["ra"], r["dec"])
        if ty and ty != "-":
            notes.append("puente TNS: %s %s z=%s" % (nm, ty, tz))
            if norm(nm) not in r["names"] and r["iau"]:
                notes.append("el puente TNS devuelve otro nombre")
            elif zclean(tz):
                r["zall"].append((zclean(tz), "unknown", "TNS (puente ALeRCE)"))
            if "BL" not in ty and not ("otro nombre" in notes[-1]):
                why.append("TNS: " + ty)
    doubt = bool(why)
    if why:
        notes.append("dudas de tipo: " + "; ".join(dict.fromkeys(why)))
    if rl and rl[1] == "unk" and not r["sample"]:
        notes.append("Rochester: sin tipo")
    on, op, oname = 0, 0, ""
    for c in g:
        m = re.match(r"OSC: (\d+) puntos", c["phot"])
        if m and int(m[1]) >= 10 and not r["sample"]:
            on, oname = int(m[1]), c["names"][0]
    if on:
        o = osc_lc(oname)
        if o:
            on, op = o[0], o[1]
            notes.append("OSC (JSON): %d detecciones opticas en [-40,+150] d del pico, %d noches pre-maximo en la mejor banda; %s" % o)
        else:
            on = 0
            notes.append("OSC: sin JSON en GitHub; fotometria no verificada")
    if lc and not r["jd"] and lc["span"] > 300:
        lc = None
    nph = max(lc["n"] if lc else 0, on)
    prem = bool(lc and lc["pre"] >= 2 and lc["n"] >= 15) or (on >= 15 and op >= 2)
    if r["ra"] is not None and (r["iau"] in SPECIAL or (not r["sample"] and not doubt and nph >= 15 and prem)):
        nh = ned_hosts(r["ra"], r["dec"])
        if nh:
            notes.append("NED a <=20 arcsec: " + "; ".join("%s z=%s %s (%.1f arcsec)" % x for x in nh[:3]))
        for nm, hz, fl, _ in nh:
            if ndec(hz) >= 3 and fl.upper().startswith("S") and any(abs(float(hz) - float(x[0])) <= 0.01 for x in r["zall"]):
                r["zall"].append((hz, "host_lines", "NED %s" % nm))
                break
    # z de host de Rochester lejos de todo lo demás: fotométrico o galaxia equivocada; no se elige
    oth = [(float(x[0]), ndec(x[0])) for x in r["zall"] if x[2].startswith(("muestra", "ZTF BTS", "TNS", "Srini", "Anand", "Corsi"))]
    r["zall"] = [(a, "host_phot" if c.startswith(("Rochester z host", "OSC")) and oth and
                  min(abs(float(a) - o) - (0.006 if n > 2 else 0.01) for o, n in oth) > 0 else b, c) for a, b, c in r["zall"]]
    # z
    z = zq = zs = ""
    if r["zall"]:
        z, zq, zs = max(r["zall"], key=lambda x: (x[1] != "host_phot", x[1] == "host_lines" and ndec(x[0]) >= 3, min(ndec(x[0]), 3), x[1] == "host_lines",
                                                  -next((i for i, p in enumerate(ZPRI) if x[2].startswith(p)), 8)))
        bad = sorted({"%s=%s" % (x[2], x[0]) for x in r["zall"]
                      if abs(float(x[0]) - float(z)) > max(0.003, 0.6 * 10 ** -max(ndec(x[0]), 1))})
        if bad:
            notes.append("z discrepante: " + "; ".join(bad))
    smp = [c for c in g if c["sample"]]
    if smp and z and smp[0]["z"] and abs(float(smp[0]["z"]) - float(z)) > 0.001:
        notes.append("z nuestro=%s" % smp[0]["z"])
    phot = [c["phot"] for c in g if c["phot"]] + ([VIZ_PHOT[r["iau"]]] if r["iau"] in VIZ_PHOT else [])
    for pre, txt in (("GAIA", "Gaia Alerts G (alias %s)"), ("ATLAS", "ATLAS c,o (alias %s; forzada requiere registro)")):
        al = next((v for k, v in r["names"].items() if k.startswith(pre)), "")
        if al and not (pre == "GAIA" and any("Gaia" in p for p in phot)):
            phot.append(txt % al)
    grb = [c["grb"] for c in g if c["grb"]]
    grb = next((x for x in grb if not x.startswith("si")), grb[0] if grb else "")
    notes += [c["note"] for c in g if c["note"]]
    if not smp and any(c["src"].startswith("catálogo") for c in g):
        notes.append("ya esta en catalog/objects/merged.csv, pero no en la muestra de entrenamiento")
    zspec = bool(z) and ndec(z) >= 3
    usable = not smp and not doubt and zspec and prem and nph >= 15
    if usable:
        notes.append("USABLE")
    lo = [m for m in r["lobj"] if m["sid"] == "1"]
    for m in lo:
        notes.append("LSST %s: n=%s (%s), MJD %.0f-%.0f" % (m["oid"], m["n_det"], ",".join(f"{b}:{n}" for b, n in sorted(lb[m["oid"]].items())),
                                                           float(m["firstmjd"]), float(m["lastmjd"])))
    if not r["ztf"] and mm and lc:
        r["ztf"] = oid_to_ztf(mm["oid"])
    uniq = lambda xs, j: j.join(dict.fromkeys(x for x in xs if x))  # noqa: E731
    return dict(
        name_iau=r["iau"], name_ztf=r["ztf"], other_names=uniq([v for k, v in r["names"].items() if k not in (r["iau"], r["ztf"])], "; "),
        ra="" if r["ra"] is None else r["ra"], dec="" if r["dec"] is None else r["dec"], z=z, z_source=zs,
        z_decimals=ndec(z) if z else "", z_quality=zq, type_text=" || ".join(types), type_source="; ".join(srcs),
        class_conf="dudosa" if doubt else "firme", grb_assoc=grb, in_sample="yes" if smp else "no",
        sample_name="; ".join(r["sample"]), alerce_oid=oid_to_ztf(mm["oid"]) if mm else "", alerce_ndet=mm["n_det"] if mm else "",
        alerce_bands=lc["bands"] if lc else "", alerce_first_mjd="%.3f" % float(mm["firstmjd"]) if mm else "",
        alerce_last_mjd="%.3f" % float(mm["lastmjd"]) if mm else "", lsst_oid="; ".join(m["oid"] for m in lo),
        other_photometry=uniq(phot, " | "), spectra=uniq([c["spec"] for c in g], " | "), refs=uniq([c["ref"] for c in g], "; "),
        notes=uniq(notes, " | "), _n=nph, _pre=prem, _zs=zspec, _us=usable, _src=srcs, _db=doubt, _on=on, _op=op, _lc=lc)


def main():
    os.makedirs(RAW, exist_ok=True)
    load_sample()
    bts, roch = load_bts(), load_rochester()
    for f in (load_osc, load_wiserep, load_gaia, load_fink, load_sousa):
        f()
    nosn = load_grbsn()
    load_papers()
    for n, z, q, ref, note, ty, grb in LIT:
        claim("literatura", [n], ty, z=z, zq=q, ref=ref, note=note, grb=grb, zsrc=ref)
    groups, near = merge()
    owner, recs = {}, []
    for g in groups:
        if not any(c["typ"] and is_bl(c["typ"]) for c in g):
            continue
        names = {}
        for c in g:
            for n in c["names"]:
                names.setdefault(norm(n), n)
        rl = next((roch[k] for k in names if k in roch), None)
        bl = next((bts[k] for k in names if k in bts), None)
        for n in ([rl[0]] + rl[7] if rl else []) + ([bl["ZTFID"], bl["IAUID"]] if bl else []):
            if norm(n):
                names.setdefault(norm(n), n)
        hit = next((owner[k] for k in names if k in owner), None)  # segunda unión: alias de Rochester o BTS
        if hit:
            hit["g"] += g
            hit["names"].update(names)
            hit["rl"], hit["bl"] = hit["rl"] or rl, hit["bl"] or bl
        else:
            hit = dict(g=list(g), names=names, rl=rl, bl=bl)
            recs.append(hit)
        for k in hit["names"]:
            owner[k] = hit
    for r in recs:
        g, rl, bl = r["g"], r["rl"], r["bl"]
        cs = sorted((c for c in g if c["ra"] is not None),
                    key=lambda c: next((i for i, p in enumerate(PRI) if c["src"].startswith(p)), 9))
        r["ra"], r["dec"] = (cs[0]["ra"], cs[0]["dec"]) if cs else ((rl[3], rl[4]) if rl else (None, None))
        r["jd"] = (rl[8] if rl else None) or next((c["jd"] for c in g if c["jd"]), None)
        pref = [norm(x) for x in ([rl[0]] if rl else []) + ([bl["IAUID"]] if bl else [])]
        r["iau"] = next((k for k in pref if re.match(r"SN(18|19|20)\d\d[A-Za-z]+$", k)), "") or next(iter(sorted(k for k in r["names"] if re.match(r"SN(18|19|20)\d\d[A-Za-z]+$", k))), "")
        zn = sorted(k for k in r["names"] if re.match(r"ZTF\d\d[a-z]{7}$", k))
        r["ztf"] = next((norm(c["sample"]) for c in g if c["sample"].startswith("ZTF")), "") or (norm(bl["ZTFID"]) if bl else "") or (zn[0] if zn else "")
        r["zall"] = [(c["z"], c["zq"], c["zsrc"]) for c in g if c["z"]]
        if rl:
            r["zall"] += [(rl[6], "host_lines", "Rochester z host (%s)" % rl[2])] if rl[6] else []
            r["zall"] += [(rl[5], "unknown", "Rochester")] if rl[5] else []
        if bl and zclean(bl["redshift"]):
            r["zall"].append((zclean(bl["redshift"]), "unknown", "ZTF BTS"))
        r["sample"] = sorted({c["sample"] for c in g if c["sample"]})
        r["zobj"], r["lobj"] = [], []
    # ALeRCE: una carga de posiciones y consultas por lotes, en serie
    ok = [r for r in recs if r["ra"] is not None]
    for m in tap("SELECT c.src, o.oid, o.sid, o.n_det, o.firstmjd, o.lastmjd FROM tap_upload.cat AS c JOIN alerce_tap.object AS o "
                 "ON 1=CONTAINS(POINT('ICRS',o.meanra,o.meandec),CIRCLE('ICRS',c.ra,c.dec,0.000555556))",
                 {"cat": [(i, r["ra"], r["dec"]) for i, r in enumerate(ok)]}, "xmatch"):
        if m["sid"] in ("0", "1"):
            ok[int(m["src"])]["zobj" if m["sid"] == "0" else "lobj"].append(m)
    bands = {(b["sid"], b["band"]): b["band_name"] for b in tap("SELECT sid, band, band_name FROM alerce_tap.band", tag="band")}
    oids = sorted({m["oid"] for r in recs for m in r["zobj"]})
    loids = sorted({m["oid"] for r in recs for m in r["lobj"]})
    det, fp, lb = defaultdict(list), Counter(), defaultdict(Counter)
    for k in range(0, len(oids), 60):
        ids = ",".join(oids[k:k + 60])
        for x in tap("SELECT d.oid, d.mjd, d.band, x.magpsf, x.sigmapsf, x.isdiffpos FROM alerce_tap.detection AS d "
                     "JOIN alerce_tap.ztf_detection AS x ON x.oid=d.oid AND x.measurement_id=d.measurement_id "
                     "WHERE d.sid=0 AND d.oid IN (%s)" % ids, tag="det"):
            det[x["oid"]].append(x)
        for x in tap("SELECT oid, COUNT(*) AS n FROM alerce_tap.forced_photometry WHERE sid=0 AND oid IN (%s) GROUP BY oid" % ids, tag="fp"):
            fp[x["oid"]] += int(x["n"])
    for k in range(0, len(loids), 60):
        for x in tap("SELECT oid, band, COUNT(*) AS n FROM alerce_tap.detection WHERE sid=1 AND oid IN (%s) GROUP BY oid, band"
                     % ",".join(loids[k:k + 60]), tag="ldet"):
            lb[x["oid"]][bands.get(("1", x["band"]), x["band"])] += int(x["n"])
    out = [build_row(r, det, bands, fp, lb) for r in recs]
    out.sort(key=lambda o: (o["in_sample"] == "yes", not o["_us"], o["_db"], -o["_n"], o["name_iau"], o["name_ztf"], o["other_names"]))
    with open(os.path.join(HERE, "icbl_census.csv"), "w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, COLS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    report(out, near, nosn)


def report(out, near, nosn):
    new = [o for o in out if o["in_sample"] == "no"]
    firm = [o for o in new if not o["_db"]]
    print("total", len(out), "| en muestra", len(out) - len(new), "| nuevas", len(new), "| firmes", len(firm), "| usables", sum(o["_us"] for o in new),
          "| nuevas sin posicion", sum(o["ra"] == "" for o in new))
    print("firmes: z>=3 dec", sum(o["_zs"] for o in firm), ">=15 puntos", sum(o["_n"] >= 15 for o in firm), "pre-max", sum(o["_pre"] for o in firm),
          "solo falla z", sum(not o["_zs"] and o["_n"] >= 15 and o["_pre"] for o in firm))
    cs, cn = Counter(), Counter()
    for o in out:
        for s in o["_src"]:
            cs[s] += 1
            cn[s] += o["in_sample"] == "no"
    for s, n in cs.most_common():
        print("  %-24s %4d  nuevas %4d" % (s, n, cn[s]))
    print("LSST:", [(o["name_iau"], o["in_sample"], o["lsst_oid"]) for o in out if o["lsst_oid"]])
    print("pares a 2-15 arcsec:", near)
    print("GRBSN descartados:", len(nosn), nosn)
    print("fallos:", STATUS)
    for tag, sel in (("USABLE", [o for o in firm if o["_us"]]), ("SOLO-Z", [o for o in firm if not o["_zs"] and o["_n"] >= 15 and o["_pre"]])):
        for o in sel:
            print(tag, o["name_iau"] or o["other_names"][:30], o["name_ztf"], "z", o["z"], o["z_quality"], o["z_source"], "| ZTF", o["alerce_bands"],
                  "pre", o["_lc"]["pre"] if o["_lc"] else "", "| OSC n,pre", o["_on"], o["_op"], "|", o["grb_assoc"], "|", o["type_source"])


if __name__ == "__main__":
    main()
