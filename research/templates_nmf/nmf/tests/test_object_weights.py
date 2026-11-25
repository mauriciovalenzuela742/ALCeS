"""Pesos por objeto de `run_grid.object_weights` (2026-11-25). `run_grid` importa gpimg."""
import os
import sys

import numpy as np
import pytest

pytest.importorskip("gpimg")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import run_grid as R  # noqa: E402


def test_none_da_unos():
    assert np.allclose(R.object_weights(["pocas", "multi"], "none"), 1.0)


def test_bands_iguala_el_peso_total_de_los_grupos():
    g = np.array(["pocas"] * 8 + ["multi"] * 2)
    w = R.object_weights(g, "bands", cap=10.0)
    assert np.isclose(w.mean(), 1.0)
    assert np.isclose(w[g == "pocas"].sum(), w[g == "multi"].sum())


def test_bands_limita_el_cociente_entre_grupos():
    g = np.array(["pocas"] * 90 + ["multi"] * 3)
    w = R.object_weights(g, "bands", cap=5.0)
    assert np.isclose(w[g == "multi"][0] / w[g == "pocas"][0], 5.0)


def test_un_solo_grupo_no_cambia_nada():
    assert np.allclose(R.object_weights(["pocas"] * 4, "bands"), 1.0)
