"""Pérdida de flujo según el desfase de la posición (`forced_offset.py`, 2026-12-06)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import forced_offset as O  # noqa: E402


def test_prediccion_gaussiana():
    # ajuste de amplitud con PSF gaussiana a un desfase δ: exp(−δ²/(4σ²))
    sigma = 2.0 / 2.3548
    delta = 0.8
    exact = -2.5 * np.log10(np.exp(-delta ** 2 / (4 * sigma ** 2)))
    assert np.isclose(O.predicted_dm(delta, 2.0), exact, rtol=1e-3)
    assert O.predicted_dm(0.0, 2.0) == 0.0


def test_separacion_y_resumen():
    assert np.isclose(O.sep_arcsec(10.0, 0.0, 10.0, 1.0 / 3600), 1.0, atol=1e-6)
    d = pd.DataFrame({"sn": ["a", "a", "b"], "service": "ZTF", "band": "g",
                      "delta": [0.0, 0.0, 1.0], "fwhm": [2.0, 2.0, 2.0],
                      "ratio": [1.0, 1.0, 10 ** (-0.4 * O.predicted_dm(1.0, 2.0))], "snr": 20.0})
    ep, tab = O.summarize(d)
    assert np.allclose(ep["dm"], ep["dm_pred"], atol=1e-9)
    assert tab["n_ep"].sum() == 1          # δ = 0 cae fuera del primer intervalo (0, 0.1]
