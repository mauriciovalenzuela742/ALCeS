"""Tests de las imágenes GP (ln λ × t) y de la alineación por el máximo.

    python -m pytest research/templates_nmf/nmf/tests -q

Los tests de máscara, pesos y máximo no necesitan gpimg. Los que ajustan un GP se saltan si
gpimg no está instalado (necesita compilar C; ver ../../requirements.txt).
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import gpgrid  # noqa: E402
import peak  # noqa: E402

WAVES = {"u": 3640.0, "B": 4350.0, "g": 4770.0, "V": 5400.0, "r": 6190.0, "i": 7600.0}


# --- selección de bandas, máscara y pesos ---------------------------------------------------

def test_select_bands_deja_las_seis_con_mas_puntos():
    band = np.array(list("abcdefgh") + list("abcdef") * 3)
    keep, dropped = gpgrid.select_bands(band)
    assert dropped == ["g", "h"]
    assert set(band[keep]) == set("abcdef")


def test_select_bands_sin_cambios_con_seis_o_menos():
    keep, dropped = gpgrid.select_bands(np.array(list("uBgVri")))
    assert keep.all() and dropped == []


def test_support_mask_cerca_y_lejos_de_los_datos():
    t_grid = np.array([-30.0, 0.0, 5.0, 30.0])
    lnw_grid = np.log([5000.0, 9000.0])
    m = gpgrid.support_mask([0.0], [np.log(5000.0)], t_grid, lnw_grid, lt=10.0, llam=0.1)
    assert m[0].tolist() == [False, True, True, False]
    assert not m[1].any()  # ln(9000/5000) = 0.59, casi 6 longitudes de escala


def test_support_mask_con_corrimiento_por_fila():
    m = gpgrid.support_mask([20.0], [np.log(5000.0)], np.array([0.0]), np.log([5000.0, 5000.0]),
                            lt=5.0, llam=0.1, shift=np.array([20.0, 0.0]))
    assert m[:, 0].tolist() == [True, False]


def test_select_bands_prioriza_cobertura_en_lambda():
    # 8 bandas: UVW2 y J con pocos puntos (3) y muchas ópticas; con λ se conservan los extremos.
    lam_of = {"W2": 2000, "U": 3500, "B": 4400, "g": 4800, "V": 5400, "r": 6200, "i": 7600,
              "J": 12300}
    npts = {"W2": 3, "U": 5, "B": 20, "g": 30, "V": 20, "r": 40, "i": 30, "J": 3}
    band = np.array([b for b, n in npts.items() for _ in range(n)])
    lam = np.array([lam_of[b] for b in band], float)
    keep, dropped = gpgrid.select_bands(band, 6, lam)
    kept = set(np.unique(band[keep]))
    assert {"W2", "J"} <= kept and len(kept) == 6 and len(dropped) == 2
    keep0, _ = gpgrid.select_bands(band, 6)                         # sin λ: por número de puntos
    assert "W2" not in set(band[keep0]) and "J" not in set(band[keep0])


def test_support_mask_max_dlnw():
    # Con llam = 0.44 (típico), 7000 Å está a 0.34 en ln λ de 5000 Å: dentro de una longitud de
    # escala, pero fuera con max_dlnw = 0.15.
    t_grid = np.array([0.0])
    lnw_grid = np.log([5000.0, 5500.0, 7000.0])
    args = ([0.0], [np.log(5000.0)], t_grid, lnw_grid)
    assert gpgrid.support_mask(*args, lt=10.0, llam=0.44)[:, 0].tolist() == [True, True, True]
    m = gpgrid.support_mask(*args, lt=10.0, llam=0.44, max_dlnw=0.15)
    assert m[:, 0].tolist() == [True, True, False]


def test_pixel_weights():
    var = np.array([[4.0, 4.0], [0.0, 1.0]])
    mask = np.array([[True, False], [True, True]])
    w = gpgrid.pixel_weights(var, mask, ncorr=2.0)
    assert w.tolist() == [[0.125, 0.0], [0.0, 0.5]]


def test_correlation_factor():
    assert gpgrid.correlation_factor(30.0, 0.3, 3.0, 0.05) == pytest.approx(60.0)
    assert gpgrid.correlation_factor(1.0, 0.01, 3.0, 0.05) == 1.0


# --- máximo ---------------------------------------------------------------------------------

def test_curve_peak_refina_con_parabola():
    t = np.arange(0.0, 20.0, 1.0)
    y = -(t - 7.3) ** 2
    tp, err, i = peak.curve_peak(t, y, np.full_like(t, 1e-6))
    assert tp == pytest.approx(7.3, abs=1e-9)
    assert i == 7


def test_check_peak():
    t_data = np.array([0.0, 4.0, 12.0])
    assert peak.check_peak(5.0, 5, 20, t_data, window=10.0) == ""
    assert peak.check_peak(5.0, 0, 20, t_data, window=10.0) == "borde"
    assert peak.check_peak(-1.0, 5, 20, t_data, window=10.0) == "sin_datos_antes"
    assert peak.check_peak(13.0, 5, 20, t_data, window=10.0) == "sin_datos_despues"


def synthetic_image(t, wave, t_peak):
    """Gaussiana en t con máximo t_peak(λ) y un continuo azul que cae con λ."""
    tp = np.broadcast_to(np.asarray(t_peak, float), wave.shape)
    amp = (wave / 5000.0) ** -1.0
    return amp[:, None] * np.exp(-0.5 * ((t[None, :] - tp[:, None]) / 12.0) ** 2)


def test_find_peaks_tres_variantes():
    t = np.arange(-20.0, 60.0, 0.5)
    wave = np.geomspace(3500.0, 8000.0, 12)
    shifts = np.linspace(0.0, 8.0, wave.size)  # el máximo llega más tarde en el rojo
    mean = synthetic_image(t, wave, shifts)
    var = np.full_like(mean, 1e-8)
    t_data = np.arange(-20.0, 60.0, 3.0)
    lnw_data = np.log(list(WAVES.values()))
    pk = peak.find_peaks(t, wave, mean, var, t_data, lnw_data, window=10.0, llam=0.3)
    j = int(np.argmin(np.abs(wave - 5500.0)))
    assert pk["band"][2] == "" and pk["band"][0] == pytest.approx(shifts[j], abs=0.05)
    assert pk["bol"][2] == "" and shifts[0] < pk["bol"][0] < shifts[-1]
    tps, _, why = pk["perlambda"]
    assert all(w == "" for w in why)
    assert np.allclose(tps, shifts, atol=0.05)


def test_find_peaks_fuera_de_lambda():
    t = np.arange(-20.0, 60.0, 0.5)
    wave = np.array([3000.0, 5500.0])
    mean = synthetic_image(t, wave, 0.0)
    pk = peak.find_peaks(t, wave, mean, np.full_like(mean, 1e-8), np.arange(-20, 60, 3.0),
                         [np.log(5500.0)], window=10.0, llam=0.05)
    assert pk["perlambda"][2][0] == "fuera_de_lambda"
    assert pk["perlambda"][2][1] == ""


def test_bol_curve_suma_nu_dlnlambda():
    wave = np.array([4000.0, 5000.0])
    mean = np.ones((2, 3))
    fb, sb = peak.bol_curve(mean, np.zeros_like(mean), wave)
    c = peak.C_AA / wave * np.abs(np.gradient(np.log(wave)))
    assert np.allclose(fb, c.sum())
    assert np.allclose(sb, 0.0)


# --- con gpimg ------------------------------------------------------------------------------

def test_gp_recupera_el_maximo_de_una_curva_sintetica():
    pytest.importorskip("gpimg")
    rng = np.random.default_rng(3)
    z, t0 = 0.02, 55000.0
    rows = []
    for b, lam in WAVES.items():
        for tr in np.arange(-18.0, 70.0, 2.5) + rng.uniform(-0.5, 0.5):
            f = 100.0 * (lam / 5000.0) ** -1.0 * np.exp(-0.5 * (tr / 12.0) ** 2) + 5.0
            rows.append((t0 + tr * (1 + z), b, lam * (1 + z), f))
    mjd, band, lam_obs, flux = (np.array(x) for x in zip(*rows))
    flux = flux + rng.normal(0.0, 0.5, flux.size)
    obj = gpgrid.fit_object("sint", mjd, band, lam_obs, flux, np.full(flux.size, 0.5), z, t0=t0)
    tf = np.arange(obj.t.min(), obj.t.max(), 0.5)
    wave = np.geomspace(3600.0, 7600.0, 15)
    mean, var = gpgrid.predict_image(obj, tf, wave)
    pk = peak.find_peaks(tf, wave, mean, var, obj.t, obj.lnw, obj.length_time, obj.length_wave)
    for v in ("bol", "band"):
        assert pk[v][2] == "", v
        assert abs(pk[v][0]) < 1.0, (v, pk[v][0])
    # Imagen alineada: el máximo de la fila de 5500 Å queda en t = 0.
    t_grid = np.arange(-30.0, 60.0, 1.0)
    m, _ = gpgrid.predict_image(obj, t_grid, [5500.0], shift=pk["band"][0])
    assert abs(t_grid[np.argmax(m[0])]) <= 1.0
