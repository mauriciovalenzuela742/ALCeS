"""Tests de la validación cruzada doble contra la fotometría (`photcv`), sin gpimg.

    python -m pytest research/templates_nmf/nmf/tests -q
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import photcv as P  # noqa: E402

T = np.arange(-20.0, 61.0, 3.0)
LNW = np.log(np.geomspace(3500.0, 8500.0, 8))


def _components():
    tt, ll = np.meshgrid(T, LNW)
    c1 = np.exp(-0.5 * (tt / 10.0) ** 2) * np.exp(-(ll - LNW[0]))        # pico azul temprano
    c2 = np.exp(-0.5 * ((tt - 25.0) / 15.0) ** 2) * (ll - LNW[0] + 0.2)    # rojo tardío
    return np.array([c1, c2])


def _sample(n_obj=40, n_pts=60, noise=0.02, seed=0):
    rng = np.random.default_rng(seed)
    C = _components()
    k, nw, nt = C.shape
    V, pts = [], []
    for _ in range(n_obj):
        w = rng.uniform(0.5, 2.0, k)
        V.append((w[:, None, None] * C).sum(0).ravel())
        t = rng.uniform(T[0], T[-1], n_pts)
        band = rng.integers(0, 4, n_pts)
        lnw = LNW[[1, 3, 5, 6]][band]
        A, ok = P.interp_components(C, LNW, T, lnw, t)
        y = A @ w + rng.normal(0, noise, n_pts)
        pts.append({"t": t, "lnw": lnw, "band": band.astype(str), "y": y,
                    "err": np.full(n_pts, noise)})
    V = np.array(V)
    return V, np.ones_like(V), pts, np.ones(V.shape[1], bool), (nw, nt)


def test_interp_bilineal_exacta_en_funcion_lineal():
    tt, ll = np.meshgrid(T, LNW)
    Hf = (2.0 * tt + 3.0 * ll)[None]
    t = np.array([-19.0, 0.5, 33.3, 61.0, 100.0])
    lnw = np.array([LNW[0] + 0.01, 8.5, 8.9, LNW[-1], 8.5])
    A, ok = P.interp_components(Hf, LNW, T, lnw, t)
    exp = 2.0 * t + 3.0 * lnw
    assert ok.tolist() == [True, True, True, False, False]
    assert np.allclose(A[ok, 0], exp[ok])


def test_interp_invalida_vecinos_nan():
    Hf = np.ones((1, LNW.size, T.size))
    Hf[0, 2, 5] = np.nan
    A, ok = P.interp_components(Hf, LNW, T, [0.5 * (LNW[2] + LNW[3])], [0.5 * (T[5] + T[6])])
    assert not ok[0]


def test_split_alterna_por_banda():
    t = np.array([5, 1, 3, 2, 4, 6.0])
    band = np.array(["g", "g", "g", "r", "r", "r"])
    fit = P.split_points(t, band)
    assert fit.tolist() == [True, True, False, True, False, True]


def test_aligned_times_escalar_y_por_fila():
    t = np.array([10.0, 20.0])
    assert np.allclose(P.aligned_times(t, None, 5.0), [5.0, 15.0])
    lnw_grid = np.log([4000.0, 6000.0, 8000.0])
    rows_ok = np.array([True, False, True])
    s = P.aligned_times(t, np.log([4000.0, 8000.0]), np.array([2.0, 99.0, 4.0]), lnw_grid,
                        rows_ok)
    assert np.allclose(s, [8.0, 16.0])


def test_phot_cv_encuentra_k_verdadero_y_chi2_cercano_a_1():
    V, Wt, pts, good, shape = _sample()
    res = {k: P.phot_cv(V, Wt, pts, good, shape, LNW, T, k, alpha=0.0, n_folds=4, n_iter=400)
           for k in (1, 2, 4)}
    m1, m2, m4 = res[1][0], res[2][0], res[4][0]
    assert m1 > 5 * m2                 # con una sola componente no alcanza
    assert 0.5 < m2 < 2.0              # el k verdadero ajusta al nivel del ruido
    assert m4 > 0.9 * m2               # más componentes no mejoran (sin sobreajuste premiado)
    assert res[2][3] == len(pts)


def test_band_groups_por_numero_de_bandas():
    pts = [{"band": np.array(["g", "r", "g"])}, {"band": np.array(["B", "g", "r", "i"])}, None]
    assert P.band_groups(pts).tolist() == ["pocas", "multi", "pocas"]


def test_phot_cv_por_grupo_y_reporte():
    V, Wt, pts, good, shape = _sample()
    groups = np.array(["a" if i % 3 else "b" for i in range(len(pts))])
    gout = {}
    m, sd, folds, n = P.phot_cv(V, Wt, pts, good, shape, LNW, T, 2, alpha=0.0, n_folds=4,
                                n_iter=400, stat="group", groups=groups, group_out=gout)
    assert set(gout) == {"a", "b"}
    assert len(folds) == 4 and n == len(pts)
    # cada pliegue es el promedio de las medianas de sus grupos
    assert np.allclose(folds, [np.mean([gout["a"][i], gout["b"][i]]) for i in range(4)])
    # sin groups, stat="group" no tiene sentido
    import pytest
    with pytest.raises(ValueError):
        P.phot_cv(V, Wt, pts, good, shape, LNW, T, 2, alpha=0.0, stat="group")
