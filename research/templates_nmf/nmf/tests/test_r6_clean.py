"""Control de ATLAS y rango del máximo (2026-12-04), sin gpimg."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import peak  # noqa: E402
import run_grid  # noqa: E402


def _tables(shift):
    t = np.arange(60000.0, 60020.0, 2.0)
    al = pd.DataFrame({"sn": "a", "band": "ztfr", "mjd": t, "fnu_ujy": 100.0})
    fo = pd.DataFrame({"sn": "a", "band": ["atlaso"] * t.size, "mjd": t + 0.5,
                       "fnu_ujy": 90.0 + shift, "err": 5.0})
    return fo, al


def test_bad_atlas_respeta_datos_buenos():
    fo, al = _tables(0.0)
    assert not run_grid.bad_atlas(fo, al).any()


def test_bad_atlas_un_punto_y_banda_entera():
    fo, al = _tables(0.0)
    fo.loc[3, "fnu_ujy"] = -500.0
    assert run_grid.bad_atlas(fo, al).sum() == 1
    fo, al = _tables(-1400.0)
    extra = pd.DataFrame({"sn": ["a", "a"], "band": ["atlaso", "atlasc"], "mjd": [60100.0, 60100.0],
                          "fnu_ujy": [-1400.0, 50.0], "err": [5.0, 5.0]})
    bad = run_grid.bad_atlas(pd.concat([fo, extra], ignore_index=True), al)
    assert bad[:-1].all() and not bad[-1]


def test_bol_range_ignora_el_uv_temprano():
    t = np.arange(-20, 60, 0.5)
    wave = np.array([2000.0, 2500.0, 4000.0, 5500.0, 7000.0])
    opt = np.exp(-(t - 10) ** 2 / 200.0)
    uv = 50 * np.exp(-(t + 5) ** 2 / 8.0)
    mean = np.array([uv, uv, opt, opt, opt])
    a = (t, wave, mean, np.full_like(mean, 1e-8), np.arange(-20, 60, 3.0), np.log(wave))
    assert peak.find_peaks(*a, window=10.0, llam=0.3)["bol"][0] < 0
    pk = peak.find_peaks(*a, window=10.0, llam=0.3, bol_range=(3300.0, 8800.0))
    assert abs(pk["bol"][0] - 10.0) < 0.5
