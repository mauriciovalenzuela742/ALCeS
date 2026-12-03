import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import uvnir_fill as U  # noqa: E402

WAVE = np.geomspace(1600, 11000, 38)


def base(ph):
    return np.zeros((WAVE.size, np.size(ph)))


def table(fn, sel, sn="a", ph=0.0, off=0.0):
    w = WAVE[sel]
    return pd.DataFrame({"sn": sn, "spec": sn + str(ph), "phase": ph, "wave": w,
                         "y_mw": fn(w) + off, "y_total": fn(w) + off, "err": 0.01})


def test_recupera_forma_sin_depender_de_la_escala():
    def f(w):
        return 2.0 * np.log(w / 4000.0)
    t = pd.concat([table(f, WAVE < 4500, "a", off=5.0), table(f, (WAVE > 2500) & (WAVE < 4500), "b",
                                                              off=-9.0)])
    d = U.EmpiricalLogShape(base, t, WAVE).delta([0.0, 50.0])
    lo = np.searchsorted(WAVE, U.CORE[0])
    for i in (0, 1):                                  # lejos en fase: la época más cercana
        assert np.allclose(d[:lo, i], f(WAVE[:lo]) - f(WAVE[lo]))
    assert np.all(d[lo:] == 0)                        # sin espectros rojos: forma base
    assert np.all(np.isfinite(d))


def test_sn_con_muchas_epocas_no_domina():
    a = pd.concat([table(lambda w: np.log(w), WAVE < 4500, "a", ph=p) for p in (-0.1, 0.0, 0.1)])
    b = table(lambda w: 3 * np.log(w), WAVE < 4500, "b")
    d = U.EmpiricalLogShape(base, pd.concat([a, b]), WAVE).delta([0.0])[:, 0]
    lo = np.searchsorted(WAVE, U.CORE[0])
    assert np.isclose(d[0], 2 * np.log(WAVE[0] / WAVE[lo]), rtol=0.01)


def test_bin_rows_sin_senal_es_nan():
    rng = np.random.default_rng(0)
    lam = np.arange(1500, 12000, 2.0)
    y, _ = U.bin_rows(lam, rng.normal(0, 1, lam.size) + 0.01, WAVE)
    assert np.isnan(y).mean() > 0.9
    y, _ = U.bin_rows(lam, np.full(lam.size, 3.0) + rng.normal(0, 0.1, lam.size), WAVE)
    assert np.allclose(y, np.log(3.0), atol=0.02)
