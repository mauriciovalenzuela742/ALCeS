"""Efecto del UV calibrado en LSST: r8u frente a r9 y sus variantes (plan UV, A6, 2026-12-18).

Lee los DUMP de SNANA (WFD y DDF, baseline v5.3.7, misma semilla) y reporta, por variante:
- eficiencia con incertidumbre (nmf/sim_eff_unc.py, referencia r8u);
- N(z) de las detectadas (bit 1 de SIM_SEARCHEFF_MASK): mediana, p16–p84, fracción a z > 0.3 y z > 0.6;
- color u − g en el pico de las detectadas por intervalo de z (la pista de z que depende del UV).
Uso (cluster): python uv/r9_compare.py --out uv/r9_compare
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
NMF = os.path.join(HERE, "..", "nmf")
sys.path.insert(0, NMF)
from compare_snana_sim import read_dump  # noqa: E402

SIM = os.path.expanduser("~/SNDATA_ROOT/SIM")
MODELS = ["r8u", "r9", "r9m", "r9lo", "r9hi", "r9e", "r9elo", "r9ehi"]  # r9e*: ε de las 11 Ic-BL
ZBINS = [0.0, 0.2, 0.4, 0.6, 0.8, 1.2]


def dump_path(model, strat):
    g = f"NMF_IcBL_{model}_{strat}_baseline_v5.3.7_10yrs"
    return os.path.join(SIM, g, g + ".DUMP")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "r9_compare"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    lines = ["# r8u frente a r9 en LSST (plan UV, A6)", ""]
    for strat in ("WFD", "DDF"):
        paths = [dump_path(m, strat) for m in MODELS]
        ok = [os.path.exists(p) for p in paths]
        mods = [m for m, o in zip(MODELS, ok) if o]
        md = os.path.join(a.out, f"eff_{strat}.md")
        subprocess.run([sys.executable, os.path.join(NMF, "sim_eff_unc.py"), "--dump",
                        *[p for p, o in zip(paths, ok) if o], "--label", *mods, "--ref", "r8u",
                        "--title", f"Eficiencia {strat}: r8u frente a r9", "--out", md], check=True)
        lines += [f"## {strat}", "", open(md, encoding="utf-8").read(), ""]
        rows, col = [], []
        for m in mods:
            d = read_dump(dump_path(m, strat))
            det = d[(d["SIM_SEARCHEFF_MASK"].fillna(0).astype(int) & 1) > 0]
            z = det["ZCMB"]
            rows.append({"modelo": m, "n_det": len(det), "z_med": z.median(), "z_p16": z.quantile(.16),
                         "z_p84": z.quantile(.84), "f_z>0.3": (z > 0.3).mean(), "f_z>0.6": (z > 0.6).mean()})
            ug = det["PEAKMAG_u"] - det["PEAKMAG_g"]
            ok_ug = np.isfinite(ug) & (det["PEAKMAG_u"] < 40)
            for lo, hi in zip(ZBINS[:-1], ZBINS[1:]):
                s = ok_ug & (z >= lo) & (z < hi)
                col.append({"modelo": m, "z": f"{lo:.1f}–{hi:.1f}", "n": int(s.sum()),
                            "u−g mediana": float(np.median(ug[s])) if s.sum() else np.nan})
        nz = pd.DataFrame(rows)
        cg = pd.DataFrame(col).pivot(index="z", columns="modelo", values="u−g mediana")[mods]
        nz.to_csv(os.path.join(a.out, f"nz_{strat}.csv"), index=False, float_format="%.4g")
        cg.to_csv(os.path.join(a.out, f"ug_{strat}.csv"), float_format="%.3f")
        lines += [f"### N(z) de las detectadas ({strat})", "", nz.to_string(index=False, float_format=lambda v: f"{v:.3f}"), "",
                  f"### u − g en el pico de las detectadas, por z ({strat})", "", cg.to_string(float_format=lambda v: f"{v:.2f}"), ""]
    open(os.path.join(a.out, "r9_compare.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
