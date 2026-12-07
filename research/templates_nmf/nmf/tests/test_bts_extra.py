"""Validación cruzada contra BTS y recalibración de V19 (2026-12-06), con una biblioteca sintética."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import bts_crossval as C  # noqa: E402
import v19_recal as V  # noqa: E402
from test_bts_sim import _library  # noqa: E402


def test_mitades_disjuntas_y_reproducibles():
    a, b = C.halves([f"S{i}" for i in range(11)], 3)
    assert not set(a) & set(b) and len(a) + len(b) == 11
    assert C.halves([f"S{i}" for i in range(11)], 3) == (a, b)


def test_grilla_v19_prefiere_el_desplazamiento_correcto(tmp_path):
    lib, tabs = _library(tmp_path)                      # una SED plana con M = −19
    truth = lib.copy()
    truth["magoff"] = 0.5                               # la "población real" es 0.5 mag más débil
    truth["magsmear"] = 0.35
    sim = V.B.simulate(truth, tabs, [1.0], 300000, np.random.default_rng(0))
    obs = sim[sim["sel"]].sample(150, random_state=1)
    res = V.grid_scan(lib, tabs, obs, None, dms=np.array([-0.5, 0.0, 0.5, 1.0]),
                      sigs=np.array([0.0, 0.35, 1.18]), n=200000)
    best = res.sort_values("score", ascending=False).iloc[0]
    assert best["dMAGOFF"] == 0.5
