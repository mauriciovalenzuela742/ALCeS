"""Fotometría UV de Swift/UVOT (SOUSA) para las Ic-BL de las muestras del template.

Uso (en el cluster: en Windows urllib no verifica algunos certificados):
    python assemble/build_sousa_icbl.py

Por qué (2026-12-02): el template debe cubrir 1600–11 000 Å en reposo y el UV no tiene datos. SOUSA
(Brown et al. 2014, Ap&SS 354, 89; https://github.com/pbrown801/SOUSA) tiene curvas UVOT reducidas
para 5 Ic-BL que entran al NMF (2006aj, 2007D, 2009bb, PTF10qts, SN 2018gep = ZTF18abukavn) y 2
que no (2007I, 2007bg).

Datos: `data/<NOMBRE>_uvotB15.1.dat` (o `.dat.nosub`), columnas Filter, MJD, Mag, MagErr,
3SigMagLim, ... en el sistema fotométrico de UVOT (Vega; Breeveld et al. 2011). No detecciones
con Mag = NULL: se descartan (solo detecciones, como las alertas de ZTF).

Conversión: m_AB = m_Vega − 2.5 log10(F0_Vega / 3631 Jy), con F0_Vega y λ_eff de cada filtro del
SVO Filter Profile Service (Swift/UVOT.<filtro>). Extinción de la Vía Láctea con CCM89+O'Donnell94
(`mw_extinction`, válida hasta 1250 Å) y E(B−V) de la muestra de cada SN.

Limitación conocida: UVW2 y UVW1 tienen fuga al rojo; en SN rojas (las Ic-BL en el UV lo son) una
parte del flujo viene de λ más largas. No se corrige aquí.

Salida: `out/sousa_icbl/photometry.csv` con las columnas de las otras muestras (survey = Swift).
"""
import os
import sys
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mw_extinction import a_lambda  # noqa: E402

SOUSA = "https://raw.githubusercontent.com/pbrown801/SOUSA/master/data/{name}{suffix}"
SVO = "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=Swift/UVOT.{f}"
FILTERS = {"UVW2": "UVW2", "UVM2": "UVM2", "UVW1": "UVW1", "U": "U", "B": "B", "V": "V"}
# sn del repo -> (muestra con E(B-V) y z, nombre en SOUSA). Verificado con HEAD el 2026-12-02.
TARGETS = {
    "2006aj": ("cfa_sesn", "SN2006aj"), "2007D": ("cfa_sesn", "SN2007D"),
    "2007I": ("cfa_sesn", "SN2007I"), "2007bg": ("cfa_sesn", "SN2007bg"),
    "2009bb": ("csp_sesn", "SN2009bb"), "PTF10qts": ("ptf_icbl", "PTF10qts"),
    "ZTF18abukavn": ("ztf_icbl", "SN2018gep"),
}
SUFFIXES = ("_uvotB15.1.dat", "_uvotB15.1.dat.nosub")
RAW = os.path.join(HERE, "..", "catalog", "objects", "raw", "swift_sousa")


def _get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "templates-nmf"})
    with urllib.request.urlopen(req, timeout=120) as f:
        return f.read().decode("utf-8", "replace")


def svo_filter(f):
    """(λ_eff [Å], F0 Vega [Jy]) del SVO FPS. Usa la copia en `RAW/svo_UVOT.<f>.xml` si existe
    (los nodos de cómputo de NLHPC no resolvían svo2.cab.inta-csic.es el 2026-12-02)."""
    path = os.path.join(RAW, f"svo_UVOT.{f}.xml")
    if not os.path.exists(path):
        os.makedirs(RAW, exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(_get(SVO.format(f=f)))
    with open(path, encoding="utf-8") as fh:
        root = ET.fromstring(fh.read())
    vals = {}
    for p in root.iter():
        if p.tag.endswith("PARAM") and p.get("name") in ("WavelengthEff", "ZeroPoint",
                                                          "PhotCalID"):
            vals[p.get("name")] = p.get("value")
    # ZeroPointType = Pogson es la forma de la ecuación de magnitudes; el sistema está en PhotCalID.
    if not str(vals.get("PhotCalID", "")).endswith("/Vega"):
        raise ValueError(f"{f}: el punto cero de SVO no es el de Vega ({vals})")
    return float(vals["WavelengthEff"]), float(vals["ZeroPoint"])


def read_sousa(text):
    rows = []
    for ln in text.splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        p = ln.split()
        if len(p) < 5 or p[2] == "NULL" or p[3] == "NULL":
            continue
        rows.append({"filter": p[0], "mjd": float(p[1]), "mag": float(p[2]),
                     "mag_err": float(p[3])})
    return pd.DataFrame(rows)


def fetch(name):
    os.makedirs(RAW, exist_ok=True)
    for suf in SUFFIXES:
        path = os.path.join(RAW, name + suf)
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                return f.read()
        try:
            text = _get(SOUSA.format(name=name, suffix=suf))
        except urllib.error.HTTPError:
            continue
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return text
    return None


def main():
    filt = {f: svo_filter(s) for f, s in FILTERS.items()}
    ab = {f: -2.5 * np.log10(zp / 3631.0) for f, (_, zp) in filt.items()}
    print("SVO λ_eff [Å] y AB−Vega:", {f: (round(filt[f][0]), round(ab[f], 3)) for f in filt})
    samples, out = {}, []
    for sn, (sample, name) in TARGETS.items():
        if sample not in samples:
            samples[sample] = pd.read_csv(os.path.join(HERE, "out", sample, "sample.csv"),
                                          dtype={"sn": str}).set_index("sn")
        s = samples[sample].loc[sn]
        text = fetch(name)
        if text is None:
            print(f"{sn}: sin archivo en SOUSA")
            continue
        d = read_sousa(text)
        d = d[d["filter"].isin(FILTERS)]
        lam = d["filter"].map(lambda f: filt[f][0]).to_numpy(float)
        m_ab = d["mag"].to_numpy() + d["filter"].map(ab).to_numpy()
        amw = a_lambda(lam, float(s["ebv_mw"]))
        f = 10 ** (-0.4 * (m_ab - amw - 23.9))
        out.append(pd.DataFrame({
            "sn": sn, "band": "uvot" + d["filter"].str.lower(), "mjd": d["mjd"].to_numpy(),
            "mag_ab": m_ab, "mag_err": d["mag_err"].to_numpy(), "lambda_eff": lam, "a_mw": amw,
            "fnu_ujy": f, "fnu_err_ujy": f * d["mag_err"].to_numpy() / 1.0857,
            "lambda_rest": lam / (1 + float(s["z_helio"])), "type": "Ic-BL",
            "survey": "Swift", "parent_sample": sample}))
        print(f"{sn} ({name}): {len(d)} detecciones; filtros "
              f"{d.groupby('filter').size().to_dict()}")
    ph = pd.concat(out, ignore_index=True)
    od = os.path.join(HERE, "out", "sousa_icbl")
    os.makedirs(od, exist_ok=True)
    ph.to_csv(os.path.join(od, "photometry.csv"), index=False, float_format="%.6g")
    print(f"{ph['sn'].nunique()} SN, {len(ph)} puntos -> {od}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
