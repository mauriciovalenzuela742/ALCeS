"""Fotometría sintética (`synphot_filters.py`, 2026-12-06)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import synphot_filters as S  # noqa: E402

LAM = np.linspace(1000.0, 20000.0, 4000)
TOPHAT = (np.linspace(5500, 7000, 300), np.ones(300))


def test_fuente_ab_plana_da_cero_y_corre_con_z():
    f0 = S.F0_AB * S.C_AA / LAM ** 2                     # f_ν = 3631 Jy en todo λ
    assert abs(S.ab_mags(LAM, f0, *TOPHAT)[0]) < 1e-3
    # f_λ ∝ λ^-2  ->  f_obs(λ) = (1+z) f(λ)  ->  m = −2.5 log10(1+z)
    for z in (0.1, 0.3):
        assert abs(S.ab_mags(LAM, f0, *TOPHAT, z=z)[0] + 2.5 * np.log10(1 + z)) < 1e-3


def test_filas_y_casos_degenerados():
    f0 = S.F0_AB * S.C_AA / LAM ** 2
    m = S.ab_mags(LAM, np.array([f0, 100 * f0, 0 * f0]), *TOPHAT)
    assert abs(m[1] - m[0] + 5.0) < 1e-6 and np.isnan(m[2])
    assert np.isnan(S.ab_mags(LAM, f0, *TOPHAT, z=20.0)[0])   # filtro fuera de la SED
