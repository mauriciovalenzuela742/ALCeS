"""Comparación de simulaciones SNANA de DES con los datos (`des_compare.py`, tarea T1-c, 2026-12-17)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import des_compare as C  # noqa: E402


def test_grupos_de_tipo_sim_y_datos():
    codes = [25, 29, 129, 21, 141, 23, 32, 33, 35, 39, 139, 1, 0]
    g = C.type_group(codes)
    assert list(g) == ["II", "II", "II", "IIn", "IIn", "IIb", "Ibc", "Ibc", "Ibc", "Ibc", "Ibc",
                       None, None]
    gs = C.type_group(codes, strict=True)                  # sin los tipos con "?"
    assert gs[2] is None and gs[4] is None and gs[10] is None and gs[1] == "II"


def test_seleccion_espectroscopica_solo_entre_detectados():
    params = pd.DataFrame({"deep": [False, True], "e0": [1.0, 1.0], "m50": [21.0, 22.0],
                           "width": [1e-4, 1e-4]})
    sim = pd.DataFrame({"m_r": [20.0, 20.0, 21.5, 21.5], "deep": [False, False, False, True],
                        "detected": [True, False, True, True]})
    sel = C.spec_selection(sim, params, np.random.default_rng(0))
    assert list(sel) == [True, False, False, True]


def test_fracciones_iguales_no_rechazan():
    obs = pd.Series(["II"] * 70 + ["Ibc"] * 20 + ["IIb"] * 10)
    sim = pd.Series(["II"] * 7000 + ["Ibc"] * 2000 + ["IIb"] * 1000)
    r = C.fraction_test(obs, sim)
    assert r["p"] > 0.99
    assert abs(r["frac_sim"]["II"] - 0.7) < 1e-9 and r["n_obs"]["Ibc"] == 20


def test_fracciones_distintas_rechazan():
    obs = pd.Series(["II"] * 30 + ["Ibc"] * 70)
    sim = pd.Series(["II"] * 8000 + ["Ibc"] * 2000)
    assert C.fraction_test(obs, sim)["p"] < 1e-6


def test_grupo_desde_nombre_de_tipo_simulado():
    """En las sims SNANA el subtipo está en SIM_TYPE_NAME (SNTYPE vale 120 para todas)."""
    g = C.name_group(["IIb", "Ib", "Ic", "Ic-BL", "II", "IIP", "IIn", "Ia", b"Ic "])
    assert list(g) == ["IIb", "Ibc", "Ibc", "Ibc", "II", "II", "IIn", None, "Ibc"]
