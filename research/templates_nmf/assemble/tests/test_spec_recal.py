"""Tests de la recalibración gris de espectros, de la muestra de Taddia+19 y del cruce con
WISeREP, sin red.

    python -m pytest research/templates_nmf/assemble/tests -q
"""
import math
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import build_ptf_icbl as P  # noqa: E402
import build_wiserep_icbl as W  # noqa: E402
import spec_recal as R  # noqa: E402


def test_interp_phot_log_lineal_y_huecos():
    t, f = np.array([0.0, 2.0, 10.0]), np.array([100.0, 400.0, 400.0])
    assert math.isclose(R.interp_phot(t, f, 1.0), 200.0, rel_tol=1e-9)  # media geométrica
    assert math.isclose(R.interp_phot(t, f, 2.3), 400.0)                 # ≤ 0.5 d: el punto
    assert math.isnan(R.interp_phot(t, f, 6.0, max_gap=3.0))             # hueco de 8 d
    assert math.isnan(R.interp_phot(t, f, 11.0))                         # sin punto posterior


def test_gray_scale_mediana_y_dispersion():
    phot = {"g": (np.array([0.0]), np.array([200.0])), "r": (np.array([0.0]), np.array([300.0])),
            "i": (np.array([0.0]), np.array([330.0]))}
    s, scat, n = R.gray_scale({"g": 100.0, "r": 100.0, "i": 100.0, "u": 5.0}, phot, 0.0)
    assert n == 3 and math.isclose(s, 3.0) and scat > 0
    s, scat, n = R.gray_scale({"u": 5.0}, phot, 0.0)
    assert n == 0 and math.isnan(s)


def test_recalibrate_table_escala_y_descarta_bandas_con_fotometria():
    phot = pd.DataFrame({"sn": "a", "mjd": [0.0, 10.0, 0.0], "band": ["g", "g", "r"],
                         "fnu_ujy": [200.0, 200.0, 200.0]})
    syn = pd.DataFrame({"sn": "a", "mjd": [5.0, 5.0, 0.2, 0.2],
                        "band": ["g", "u", "g", "u"], "fnu_ujy": [100.0, 50.0, 100.0, 50.0],
                        "fnu_err_ujy": 1.0})
    out = R.recalibrate_table(syn, phot, max_gap=6.0, gap_keep=2.0)
    # t=5: g se interpola (sin fotometría a ≤2 d -> se queda) y u escalado ×2
    t5 = out[out["mjd"] == 5.0].set_index("band")
    assert math.isclose(t5.loc["g", "fnu_ujy"], 200.0) and math.isclose(t5.loc["u", "fnu_ujy"], 100.0)
    # t=0.2: g tiene fotometría a 0.2 d -> se descarta; u queda
    assert out[out["mjd"] == 0.2]["band"].tolist() == ["u"]
    assert out["recal"].all()
    # sin ancla: fuera, salvo keep_unanchored
    lone = pd.DataFrame({"sn": "b", "mjd": [1.0], "band": ["g"], "fnu_ujy": [1.0],
                         "fnu_err_ujy": [0.1]})
    assert R.recalibrate_table(lone, phot).empty
    kept = R.recalibrate_table(lone, phot, keep_unanchored=True)
    assert len(kept) == 1 and not kept["recal"].iloc[0]


def test_band_set_agrega_solo_bandas_lejanas():
    anchors, extra = W.band_set({"ztfg": 4746.5, "ztfr": 6366.4})
    assert set(anchors) == {"ztfg", "ztfr"}
    assert set(extra) == {"specU", "speci", "specz"}
    _, extra = W.band_set({"u": 3639.0, "g": 4765.0, "r": 6223.0, "i": 7609.0})
    assert set(extra) == {"specz"}


def test_recalibrate_espectro_plano():
    wave = np.linspace(3000.0, 10000.0, 2000)
    flam = 3e-16 * (5000.0 / wave) ** 2          # f_nu constante
    phot = {"ztfg": (np.array([0.0]), np.array([50.0]), 4746.5),
            "ztfr": (np.array([0.0]), np.array([50.0]), 6366.4)}
    rows, scale, n = W.recalibrate(wave, flam, 5.0, math.nan, phot, max_gap=10.0)
    assert n == 0                                  # sin punto posterior: no hay ancla
    phot = {b: (np.array([0.0, 10.0]), np.array([50.0, 50.0]), lam)
            for b, (_, _, lam) in phot.items()}
    rows, scale, n = W.recalibrate(wave, flam, 5.0, math.nan, phot, max_gap=10.0)
    assert n == 2
    f = {r["band"]: r["fnu_ujy"] for r in rows}
    assert set(f) >= {"specU", "speci", "specz", "ztfg", "ztfr"}
    assert all(math.isclose(v, 50.0, rel_tol=0.02) for v in f.values())


def test_match_por_nombre_iau_o_interno():
    objs = pd.DataFrame({"sample": ["ptf_icbl", "ztf_icbl"], "sn": ["PTF10qts", "ZTF18abukavn"],
                         "keys": [{"ptf10qts"}, {"ztf18abukavn", "2018gep"}], "ebv_mw": [0, 0]})
    meta = pd.DataFrame({"iauname": ["", "2018gep", "2099zz"],
                         "internal_names": ["PTF10qts", "ATLAS18vah", "x"]})
    assert W.match(meta, objs) == [("ptf_icbl", "PTF10qts"), ("ztf_icbl", "ZTF18abukavn"), None]


def test_read_sample_taddia_con_marcas():
    tex = "\n".join([
        r"\label{tab:sample}",
        r" PTF09sk  & 13:30:51.147 & +30:20:04.88 &  SDSS J1 & 0.0355 & 36.07 & 163.6(11.6) & "
        r"0.0100 & -18.12 & \ldots & \ldots & \\",
        r"% PTF10iue & 16:00:23.103 & +37:44:56.98 & SDSS J2 & 0.1325 & 38.99 & 1 & 0.0125 & & \\",
        r" PTF12grr  & 16:25:14.523 & +24:23:17.82 & SDSS J3 & 0.16** & 39.43 & 769.9(54.6) & "
        r"0.0417 & -16.71 & \ldots & \ldots & \\",
        r"iPTF13bxl$^{\rm GRB}$ & 14:29:14.780 & +15:46:26.45 & Anon. & 0.1450 & 39.20 & 1 & "
        r"0.0368 & -15.72 & 0.00(0.10) & \ldots & \\",
        r"\enddata"])
    s = P.read_sample(tex)
    assert s["sn"].tolist() == ["PTF09sk", "PTF12grr", "iPTF13bxl"]
    assert s["z_snid"].tolist() == [False, True, False]
    assert s["grb"].tolist() == [False, False, True]
    assert math.isclose(s["ra"].iloc[0], 15 * (13 + 30 / 60 + 51.147 / 3600))


def test_to_rows_vega_a_ab_y_descarta_error_cero():
    sample = pd.DataFrame({"sn": ["iPTF15eov"], "sfx": ["15eov"], "ebv_mw": [0.0],
                           "z_helio": [0.05]})
    ph = pd.DataFrame({"suffix": ["15eov"] * 3, "band": ["B", "g", "g"], "jd": [2457000.5] * 3,
                       "mag": [20.0, 20.0, 20.0], "err": [0.1, 0.1, 0.0]})
    out = P.to_rows(ph, sample).set_index("band")
    assert len(out) == 2
    assert math.isclose(out.loc["ptfB", "mag_ab"], 19.91)
    assert math.isclose(out.loc["ptfg", "mag_ab"], 20.0)
    assert out.loc["ptfB", "mag_err"] > 0.1
    assert math.isclose(out.loc["ptfg", "fnu_ujy"], 10 ** (-0.4 * (20.0 - 23.9)))
