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


def test_stretch_factors_mediana_y_limites():
    s, ref = R.stretch_factors([10.0, 20.0, np.nan, 80.0, 2.0])
    assert ref == 15.0
    assert np.allclose(s, [10 / 15, 20 / 15, 1.0, 2.0, 0.5])


def test_stretch_factors_sin_anchos():
    s, ref = R.stretch_factors([np.nan, np.nan])
    assert np.isnan(ref) and np.allclose(s, 1.0)


def test_set_stretch_dos_lados_y_respaldo():
    from types import SimpleNamespace as NS
    objs = [NS(peaks={"bol": (0.0, 1.0, ""), "bol_width": (5.0, 10.0)}),
            NS(peaks={"bol": (0.0, 1.0, ""), "bol_width": (np.nan, 20.0)}),
            NS(peaks={"bol": (0.0, 1.0, ""), "bol_width": (15.0, 30.0)}),
            NS(peaks={"bol": (np.nan, np.nan, "borde"), "bol_width": (1.0, 1.0)})]
    info = R.set_stretch(objs, rise=True)
    assert info["n_valid"] == 3 and info["n_rise_measured"] == 2
    assert np.allclose([o.stretch for o in objs[:3]], [0.5, 1.0, 1.5])
    assert np.allclose([o.stretch_rise for o in objs[:3]], [0.5, 1.0, 1.5])
    assert not hasattr(objs[3], "stretch")
