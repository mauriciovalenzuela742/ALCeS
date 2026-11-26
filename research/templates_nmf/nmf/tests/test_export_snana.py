import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
pytest.importorskip("scipy")
import export_snana as E  # noqa: E402


def test_units_flat_lnu_gives_expected_abs_mag():
    # L_ν constante: M_AB = −2.5 log10(L_ν / 4π(10 pc)²) − 48.6 en cualquier λ.
    wave = np.geomspace(3300, 8800, 20)
    tau = np.array([-3.0, 0.0, 3.0])
    lnu = np.full((wave.size, tau.size), 1e28)
    lam = np.arange(3300, 8801, 10.0)
    _, flam = E.sed_object(lnu, wave, tau, 1.0, 1.0, lam)
    expect = -2.5 * np.log10(1e28 / E.FOUR_PI_D2) - 48.6
    assert np.allclose(E.abs_mag(flam, lam, 5500.0), expect, atol=1e-6)
    assert np.allclose(E.abs_mag(flam, lam, 4000.0), expect, atol=1e-6)


def test_phases_are_stretched_on_each_side():
    wave = np.geomspace(3300, 8800, 5)
    tau = np.array([-10.0, 0.0, 10.0])
    lnu = np.ones((wave.size, tau.size))
    phase, _ = E.sed_object(lnu, wave, tau, 0.5, 2.0, np.array([5000.0]))
    assert np.allclose(phase, [-5.0, 0.0, 20.0])


def test_no_extension_leaves_zero_outside():
    wave = np.geomspace(3300, 8800, 5)
    lnu = np.ones((wave.size, 2))
    _, flam = E.sed_object(lnu, wave, np.array([0.0, 3.0]), 1, 1, np.array([2000.0, 5000.0]))
    assert np.all(flam[:, 0] == 0) and np.all(flam[:, 1] > 0)


def test_interp_rows_clamps():
    xp = np.array([0.0, 10.0])
    fp = np.array([[0.0, 1.0], [10.0, 3.0]])
    out = E._interp_rows(np.array([-5.0, 5.0, 20.0]), xp, fp)
    assert np.allclose(out, [[0, 1], [5, 2], [10, 3]])


def test_sed_roundtrip(tmp_path):
    phase = np.array([-2.0, 0.0, 4.5])
    lam = np.array([3000.0, 3010.0, 3020.0])
    flam = np.arange(9.0).reshape(3, 3) * 1e-3
    p = str(tmp_path / "x.SED.gz")
    E.write_sed(p, phase, lam, flam, ["prueba"])
    ph, lv, fl = E.read_sed(p)
    assert np.allclose(ph, phase) and np.allclose(lv, lam) and np.allclose(fl, flam, rtol=1e-4)


def test_v19_shape_splices_at_edges(tmp_path):
    # Un SED "V19" con F_ν ∝ λ²: la forma fuera del borde rojo debe ser (λ/8800)².
    lv = np.arange(1600.0, 11001.0, 5.0)
    ph = np.array([-10.0, 0.0, 50.0])
    fnu = (lv / 5000.0) ** 2
    flam = np.tile(fnu * E.C_AA / lv ** 2, (ph.size, 1))
    E.write_sed(str(tmp_path / "a.SED.gz"), ph, lv, flam, ["sintetico"])
    (tmp_path / "NON1A.LIST").write_text("NON1A:  1  Ic-BL  a.SED\nNON1A:  2  IIP  b.SED\n")
    lam = np.array([2000.0, 5000.0, 10000.0])
    shp = E.V19Shape(str(tmp_path), lam, (3300.0, 8800.0), smooth_aa=0, edge_trim=0)
    assert shp.files == ["a.SED"]
    s = shp(np.array([-30.0, 0.0, 100.0]))
    assert np.allclose(s[:, 2], (10000 / 8800) ** 2, rtol=1e-3)
    assert np.allclose(s[:, 0], (2000 / 3300) ** 2, rtol=1e-3)


def test_v19_placeholder_is_missing_not_zero(tmp_path):
    # Como en V19: flujo 1e-12 sobre 10250 Å. La forma debe seguir con el último valor válido.
    lv = np.arange(1600.0, 11001.0, 5.0)
    ph = np.array([0.0, 10.0])
    flam = np.tile(np.where(lv <= 10250, 1.0, 1e-12), (ph.size, 1))
    E.write_sed(str(tmp_path / "a.SED.gz"), ph, lv, flam, ["sintetico"])
    (tmp_path / "NON1A.LIST").write_text("NON1A:  1  Ic-BL  a.SED\n")
    lam = np.array([10000.0, 10200.0, 10800.0])
    s = E.V19Shape(str(tmp_path), lam, (3300.0, 8800.0), smooth_aa=0)(np.array([0.0]))
    assert np.all(s > 0.5) and np.isclose(s[0, 2], s[0, 1])
