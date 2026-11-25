"""Ancho del máximo (`peak.half_widths`, 2026-11-25), sin gpimg."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import peak  # noqa: E402


def test_half_widths_gaussiana_asimetrica():
    t = np.arange(-40, 80, 0.25)
    y = np.where(t < 0, np.exp(-t ** 2 / (2 * 8.0 ** 2)), np.exp(-t ** 2 / (2 * 20.0 ** 2)))
    i = int(np.argmax(y))
    rise, dec = peak.half_widths(t, y, i)
    k = np.sqrt(2 * np.log(2))
    assert abs(rise - 8.0 * k) < 0.05
    assert abs(dec - 20.0 * k) < 0.05


def test_half_widths_sin_cruce_da_nan():
    t = np.arange(0, 20, 1.0)
    y = 1.0 - 0.01 * np.abs(t - 5)      # nunca cae a la mitad
    rise, dec = peak.half_widths(t, y, 5)
    assert np.isnan(rise) and np.isnan(dec)


def test_find_peaks_devuelve_bol_width():
    t = np.arange(-20, 60, 0.5)
    wave = np.geomspace(4000, 8000, 5)
    mean = np.exp(-t ** 2 / (2 * 10.0 ** 2))[None, :] * np.ones((wave.size, 1))
    pk = peak.find_peaks(t, wave, mean, np.full_like(mean, 1e-8), np.arange(-20, 60, 3.0),
                         np.log(wave), window=10.0, llam=0.3)
    rise, dec = pk["bol_width"]
    assert abs(dec - 10.0 * np.sqrt(2 * np.log(2))) < 0.1
