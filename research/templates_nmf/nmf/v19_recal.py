"""Recalibración de V19 contra BTS: grilla de (ΔMAGOFF global, MAGSMEAR) (2026-12-06, revisión R3 W3).

Por qué: la prueba cerrada rechaza V19 tal como lo configura ELAsTiCC. Si la causa es la función de
luminosidad (media y ancho) y no las SED, debe existir un par (desplazamiento común de MAGOFF,
MAGSMEAR) que reproduzca BTS. El mejor par es un arreglo directo para simulaciones ya hechas.

Uso:
    python nmf/v19_recal.py --sed-dir <V19 dir> --include <SIMGEN_INCLUDE V19> --out nmf/out/v19_recal
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bts_sim as B  # noqa: E402
import synphot_filters as SP  # noqa: E402

DM = np.arange(-1.0, 1.51, 0.25)
SIG = np.array([0.0, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0, 1.18])


def grid_scan(lib, tabs, obs, mw, dms=DM, sigs=SIG, n=400000, seed=0):
    """KS (z y M_r) de cada par (ΔMAGOFF, MAGSMEAR); 'score' = mín. de los dos p."""
    rows = []
    for dm in dms:
        for sg in sigs:
            l2 = lib.copy()
            l2["magoff"] = lib["magoff"] + dm
            l2["magsmear"] = sg
            sim = B.simulate(l2, tabs, l2["wgt"].to_numpy(), n, np.random.default_rng(seed), mw)
            s = sim[sim["sel"]]
            pz = stats.ks_2samp(obs["z"].dropna(), s["z"]).pvalue
            pm = stats.ks_2samp(obs["M_r"].dropna(), s["M_r"]).pvalue
            q = np.percentile(sim["M_r"].dropna(), [16, 50, 84])
            rows.append({"dMAGOFF": dm, "MAGSMEAR": sg, "p_z": pz, "p_M": pm,
                         "score": min(pz, pm), "z50_sel": float(s["z"].median()),
                         "Mr50_sel": float(s["M_r"].median()), "Mr16_vol": q[0], "Mr50_vol": q[1],
                         "Mr84_vol": q[2], "frac_sel": float(sim["sel"].mean())})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sed-dir", required=True)
    ap.add_argument("--include", required=True)
    ap.add_argument("--cadence", type=float, default=3.0)
    ap.add_argument("--n", type=int, default=400000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    filters = {b: SP.read_filter(os.path.join(B.FILTER_DIR, f"ztf-{b}.txt")) for b in "gr"}
    bts = pd.read_csv(B.BTS, dtype=str)
    names = set(bts.loc[bts["subclass"] == "Ic-BL", "sn_name"])
    obs = B.observed(pd.read_csv(B.SAMPLE, dtype={"sn": str}), pd.read_csv(B.PHOT, dtype={"sn": str}),
                     names)
    mw = obs[["a_g", "a_r"]].dropna().to_numpy()
    lib, tabs = B.load_library(a.sed_dir, a.include, filters, cadence=a.cadence)
    res = grid_scan(lib, tabs, obs, mw, n=a.n)
    res.to_csv(os.path.join(a.out, "grid.csv"), index=False, float_format="%.4g")
    best = res.sort_values("score", ascending=False).head(8)
    orig = res[(res["dMAGOFF"] == 0) & (res["MAGSMEAR"] == 1.18)]
    with open(os.path.join(a.out, "v19_recal.md"), "w", encoding="utf-8") as f:
        f.write("# Recalibración de V19 contra BTS (KS en z y M_r; score = mín p)\n\n"
                "## Configuración de ELAsTiCC (ΔMAGOFF = 0, MAGSMEAR = 1.18)\n\n")
        f.write(orig.to_string(index=False, float_format=lambda x: f"{x:.3g}") + "\n\n")
        f.write("## Mejores pares\n\n" + best.to_string(index=False,
                                                       float_format=lambda x: f"{x:.3g}") + "\n")
    print(open(os.path.join(a.out, "v19_recal.md"), encoding="utf-8").read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
