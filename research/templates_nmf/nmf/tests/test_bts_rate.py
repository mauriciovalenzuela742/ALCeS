"""Tasa implicada por BTS (`bts_rate.py`, 2026-12-06)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import bts_rate as T  # noqa: E402


def test_cc_s15_local_coincide_con_snana():
    # 0.0091 h² · 0.015 / (1 + (1/1.5)^6.1) con h = 0.7
    assert np.isclose(T.cc_s15(0.0), 0.0091 * 0.49 * 0.015 / (1 + (1 / 1.5) ** 6.1))
    assert 600 < T.cc_s15(0.0, 0.011) * 1e9 < 760


def test_vsel_sin_dispersion_es_el_volumen_hasta_el_limite():
    # M = −19.2 y m ≤ 18.5: el volumen hasta z con μ(z) − 2.5log(1+z) = 37.7 (≈ z 0.075)
    v = T.vsel_gaussian(-19.2, 0.0, alpha=1.0, n=400000)
    zt, dc, mu = T.E._comoving_table()
    zlim = np.interp(37.7, mu[1:] - 2.5 * np.log10(1 + zt[1:]), zt[1:])
    exact = T.gen_volume(0.003, zlim, 1.0)
    assert abs(v / exact - 1) < 0.02


def test_mas_dispersion_aumenta_el_volumen_seleccionado():
    assert T.vsel_gaussian(-19.2, 1.0) > 1.5 * T.vsel_gaussian(-19.2, 0.0)
