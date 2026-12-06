"""Incertidumbre de eficiencias (`sim_eff_unc.py`, 2026-12-06)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import sim_eff_unc as S  # noqa: E402


def test_wilson_contiene_p_y_se_angosta_con_n():
    lo, hi = S.wilson(42, 1000)
    assert lo < 0.042 < hi
    lo2, hi2 = S.wilson(4200, 100000)
    assert (hi2 - lo2) < (hi - lo) / 5


def test_bootstrap_de_sed_refleja_dispersion_entre_sed():
    iguales = pd.DataFrame({"sed": range(6), "n": [1000] * 6, "k": [50] * 6})
    b = S.sed_bootstrap(iguales, 2000)
    assert np.allclose(b, 0.05)                         # sin dispersión entre SED: sin error
    dispares = pd.DataFrame({"sed": range(6), "n": [1000] * 6, "k": [0, 0, 0, 0, 0, 300]})
    b = S.sed_bootstrap(dispares, 2000)
    assert abs(b.mean() - 0.05) < 0.005 and b.std() > 0.03


def test_dump_y_resumen(tmp_path):
    lines = ["VARNAMES: CID SIM_SEARCHEFF_MASK NON1A_INDEX ZCMB"]
    rng = np.random.default_rng(1)
    for i in range(3000):
        sed = i % 30
        det = rng.random() < (0.02 + 0.002 * sed)
        lines.append(f"SN: {i} {3 if det else 0} {sed} 0.1")
    p = tmp_path / "a.DUMP"
    p.write_text("\n".join(lines) + "\n")
    res, diffs = S.summarize([str(p), str(p)], ["A", "B"], ref="A", n_boot=500)
    assert res["n_sed"].tolist() == [30, 30] and res["n_gen"].tolist() == [3000, 3000]
    assert abs(diffs["dif_%"].iloc[0]) < 1e-12
