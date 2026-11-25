"""Curvas de luz de las 34 Ic-BL de (i)PTF de Taddia et al. (2019, A&A 621, A71).

Uso:
    python build_ptf_icbl.py

Fuentes:
- La fotometría no está en CDS. El paper dice que "se publicará en WISeREP", pero allí no aparece
  (2026-11-14: los objetos PTF no tienen fotometría en sus páginas). La fuente LaTeX del paper en
  arXiv (1811.09544, línea 377) tiene un enlace de Dropbox comentado con la tabla final,
  `photometry_IcBL_PTF_final.txt`, con columnas: SN, banda, JD, mag, error. Esa es la que se usa.
- La tabla de la muestra (coordenadas, z, galaxia, E(B-V)_MW) sale de la misma fuente LaTeX
  (`tab:sample`).

Sistema fotométrico (sección 2 del paper):
- P48 (r de Mould, escalada a P60) y P60 (gri z) están calibradas con estrellas SDSS (o PS1) y "se
  presentan en magnitudes AB": g, r, i, z se toman como AB.
- B y V: el paper solo dice explícitamente que en iPTF15eov (LCO) B y V están en Vega. Para B de
  P60 no lo aclara; se asume Vega, como es la convención de Johnson, y se suma en cuadratura un
  error sistemático de `BV_SYS_MAG` (del orden de la diferencia AB−Vega en B, 0.09 mag).
- Las magnitudes son observadas: sin corrección K ni por extinción. Aquí se corrige por la Vía
  Láctea con E(B-V) de IRSA (Schlafly & Finkbeiner 2011), igual que las otras muestras.
- Los puntos con error 0 se descartan.

Escribe `out/ptf_icbl/{photometry,sample,ebv_mw_irsa}.csv` con las columnas de las otras muestras.
"""
import argparse
import math
import os
import re
import sys
import tarfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "catalog", "objects", "scripts"))
from _common import fetch, parse_sexa, raw_dir  # noqa: E402
from build_csp_sesn import ebv_mw  # noqa: E402
from mw_extinction import a_lambda  # noqa: E402

SOURCE_ID = "iptf_icbl_taddia19"
PHOT_URL = "https://www.dropbox.com/s/33ydl6a3e7b08a5/photometry_IcBL_PTF_final.txt?dl=1"
EPRINT_URL = "https://arxiv.org/e-print/1811.09544"
TEX_NAME = "V3_ptfIcBl_JS.tex"
# λ_eff (Å): B, V de Bessell; g r i z de SDSS (P60 y P48 escalada a P60).
LAMBDA = {"B": 4361.0, "V": 5448.0, "g": 4702.0, "r": 6175.0, "i": 7490.0, "z": 8946.0}
# m_AB − m_Vega (Blanton & Roweis 2007).
AB_MINUS_VEGA = {"B": -0.09, "V": 0.02}
BV_SYS_MAG = 0.05


def read_phot(path):
    d = pd.read_csv(path, sep=r"\s+", header=None, names=["suffix", "band", "jd", "mag", "err"],
                    dtype={"suffix": str})
    d["band"] = d["band"].str.strip('"')
    return d


def tex_source(eprint_path):
    """Texto LaTeX del paper desde el e-print de arXiv (tar.gz)."""
    with tarfile.open(eprint_path, "r:*") as tf:
        return tf.extractfile(tf.getmember(TEX_NAME)).read().decode("utf-8", "replace")


ROW = re.compile(r"^\s*((?:i?PTF)\d{2}[a-z]+)(\$\^\{\\rm GRB\}\$)?\s*&\s*([\d:.]+)\s*&\s*"
                 r"([+-][\d:.]+)\s*&\s*([^&]*?)\s*&\s*([\d.]+)(\**)\s*&\s*([\d.]+)\s*&[^&]*&"
                 r"\s*([\d.]+)\s*&")


def read_sample(tex):
    """Filas no comentadas de `tab:sample`. `grb`: SN asociada a un GRB (la curva temprana puede
    tener el afterglow). `z_snid`: z del mejor ajuste de SNID (marca ** en el paper), no del host."""
    i = tex.index(r"\label{tab:sample}")
    j = tex.index(r"\enddata", i)
    rows = []
    for line in tex[i:j].splitlines():
        m = ROW.match(line)
        if not m:
            continue
        name, grb, ra, dec, host, z, mark, mu, ebv = m.groups()
        ra_d, dec_d = parse_sexa(ra, dec)
        rows.append({"sn": name, "ra": ra_d, "dec": dec_d, "host": host.strip(),
                     "z_helio": float(z), "z_snid": mark == "**", "grb": bool(grb),
                     "mu_t19": float(mu), "ebv_mw_t19": float(ebv)})
    return pd.DataFrame(rows)


def suffix(name):
    return re.sub(r"^i?PTF", "", name)


def to_rows(ph, sample):
    s = sample.set_index("sfx")
    ph = ph[ph["suffix"].isin(s.index) & (ph["err"] > 0) & ph["band"].isin(LAMBDA)].copy()
    ph["sn"] = ph["suffix"].map(s["sn"])
    ph["mjd"] = ph["jd"] - 2400000.5
    ph["lambda_eff"] = ph["band"].map(LAMBDA)
    ph["mag_ab"] = ph["mag"] + ph["band"].map(AB_MINUS_VEGA).fillna(0.0)
    sys_ = np.where(ph["band"].isin(list(AB_MINUS_VEGA)), BV_SYS_MAG, 0.0)
    ph["mag_err"] = np.hypot(ph["err"], sys_)
    ebv = ph["suffix"].map(s["ebv_mw"])
    ph["a_mw"] = [a_lambda(lam, e) if np.isfinite(e) else 0.0
                  for lam, e in zip(ph["lambda_eff"], ebv)]
    ph["mag_ab_mwcorr"] = ph["mag_ab"] - ph["a_mw"]
    ph["fnu_ujy"] = 10 ** (-0.4 * (ph["mag_ab_mwcorr"] - 23.9))
    ph["fnu_err_ujy"] = ph["fnu_ujy"] * ph["mag_err"] * math.log(10) / 2.5
    ph["lambda_rest"] = ph["lambda_eff"] / (1 + ph["suffix"].map(s["z_helio"]))
    ph["band"] = "ptf" + ph["band"]
    ph["type"] = "Ic-BL"
    cols = ["sn", "band", "mjd", "mag_ab", "mag_err", "lambda_eff", "a_mw", "mag_ab_mwcorr",
            "fnu_ujy", "fnu_err_ujy", "lambda_rest", "type"]
    return ph[cols].sort_values(["sn", "mjd"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "out", "ptf_icbl"))
    args = ap.parse_args(argv)
    os.makedirs(args.out, exist_ok=True)
    raw = raw_dir(SOURCE_ID)
    phot_path = fetch(PHOT_URL, os.path.join(raw, "photometry_IcBL_PTF_final.txt"))
    eprint = fetch(EPRINT_URL, os.path.join(raw, "arXiv_1811.09544.tar.gz"))

    sample = read_sample(tex_source(eprint))
    sample["sfx"] = sample["sn"].map(suffix)
    sample["type"] = "Ic-BL"
    sample["ebv_mw"] = ebv_mw(sample, os.path.join(args.out, "ebv_mw_irsa.csv"))
    ph = read_phot(phot_path)
    missing = sorted(set(ph["suffix"]) - set(sample["sfx"]))
    phot = to_rows(ph, sample)
    phot.to_csv(os.path.join(args.out, "photometry.csv"), index=False, float_format="%.6g")

    g = phot.groupby("sn")
    out = sample.drop(columns="sfx").set_index("sn")
    out["n_phot"] = g.size()
    out["bands"] = g["band"].agg(lambda b: ";".join(sorted(set(b))))
    out["n_nights"] = g["mjd"].agg(lambda m: np.unique(np.floor(m + 0.5)).size)
    out.reset_index().to_csv(os.path.join(args.out, "sample.csv"), index=False,
                             float_format="%.6g")
    dz = (out["ebv_mw"] - out["ebv_mw_t19"]).abs().max()
    print(f"{len(out)} Ic-BL de Taddia+19; {len(phot)} puntos (de {len(ph)}); "
          f"≥15 puntos: {int((out['n_phot'] >= 15).sum())}; |ΔE(B-V)_MW| máx vs. el paper: "
          f"{dz:.3f}; sin fila en la tabla: {missing or '—'} -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
