"""Calibración híbrida del UV de Ic-BL (`nmf/uv_calib.py`, tarea A3 del plan UV, 2026-12-18)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import synphot_filters as SP  # noqa: E402
import uv_calib as U  # noqa: E402


def test_tilt_x_cero_en_3300_y_uno_en_2600():
    x = U.tilt_x(np.array([2600.0, 3300.0, 5000.0, 2000.0]))
    assert abs(x[0] - 1.0) < 1e-12 and x[1] == 0.0 and x[2] == 0.0 and x[3] > 1.0


def test_aplicar_no_toca_el_optico_y_es_continuo():
    lam = np.arange(1600.0, 11001.0, 10.0)
    ph = np.array([-10.0, 0.0, 20.0])
    flam = np.ones((ph.size, lam.size))
    cal = U.UVCalib(c0=-1.0, c1=0.02, sigma_int=0.5)
    out = U.apply(ph, lam, flam, cal, draw=1.0)
    hi = lam >= 3300.0
    assert np.allclose(out[:, hi], flam[:, hi])                       # óptico intacto
    j = np.searchsorted(lam, 3300.0)
    assert np.allclose(out[:, j - 1], flam[:, j - 1], rtol=0.02)      # continuo en 3300 Å
    # Δm en 2600 Å a fase 0: c0 + draw·σ_int = −0.5 → más brillante (flujo × 10^0.2)
    k = np.searchsorted(lam, 2600.0)
    assert abs(-2.5 * np.log10(out[1, k] / flam[1, k]) - (-0.5)) < 1e-9


def test_ajuste_recupera_parametros():
    rng = np.random.default_rng(1)
    rows = []
    for o in range(10):
        eps = rng.normal(0, 0.4)
        for t in np.linspace(-8, 20, 12):
            lr = rng.choice([2246.0, 2600.0])
            x = U.tilt_x(np.array([lr]))[0]
            y = (-1.0 + 0.03 * t + eps) * x + rng.normal(0, 0.05)
            rows.append({"sn": f"o{o}", "phase": t, "lam_rest": lr, "y": y, "err": 0.05, "is_limit": False})
    cal = U.fit(pd.DataFrame(rows))
    assert abs(cal.c0 - (-1.0)) < 0.35 and abs(cal.c1 - 0.03) < 0.01
    assert 0.15 < cal.sigma_int < 0.8


def test_cotas_no_sesgan_mucho():
    """Cotas (y ≥ y_lim: UV más débil que el límite) tratadas como censura: el ajuste no se aleja
    del verdadero más que sin ellas."""
    rng = np.random.default_rng(2)
    rows = []
    for o in range(12):
        eps = rng.normal(0, 0.3)
        for t in np.linspace(-5, 15, 8):
            x = U.tilt_x(np.array([2246.0]))[0]
            y = (0.5 + eps) * x + rng.normal(0, 0.05)
            lim = y < 0.4                                    # el UV débil cae bajo el límite
            rows.append({"sn": f"o{o}", "phase": t, "lam_rest": 2246.0,
                         "y": 0.4 * x if lim else y, "err": 0.05, "is_limit": bool(lim)})
    d = pd.DataFrame(rows)
    cal = U.fit(d, phase_term=False)
    naive = U.fit(d.assign(is_limit=False), phase_term=False)
    assert abs(cal.c0 - 0.5) < abs(naive.c0 - 0.5) + 0.05
    assert abs(cal.c0 - 0.5) < 0.3


def test_residuo_sin_enrojecimiento():
    """Un objeto igual al template pero enrojecido por polvo del huésped: el residuo corregido con
    B − V queda en ~0 aunque UVM2 − V cambie mucho."""
    lam = np.arange(1600.0, 11001.0, 10.0)
    ph = np.array([-5.0, 0.0, 5.0])
    fnu = np.ones((ph.size, lam.size))
    flam = fnu * SP.C_AA / lam ** 2
    model = U.SedModel(ph, lam, flam)
    ebv = 0.3
    from mw_extinction import a_lambda
    mags = {}
    for b, l in (("UVM2", 2246.0), ("B", 4392.0), ("V", 5468.0)):
        mags[b] = model.mag(0.0, l) + float(a_lambda(np.array([l]), ebv)[0])
    y_raw = (mags["UVM2"] - mags["V"]) - (model.mag(0.0, 2246.0) - model.mag(0.0, 5468.0))
    y = U.dered_residual(mags["UVM2"], mags["B"], mags["V"], 2246.0, 4392.0, 5468.0, model, 0.0)
    assert y_raw > 0.5 and abs(y) < 0.05


def test_ajuste_con_color_recupera_c2():
    """Covariable de color (B−V en el máximo, centrada): Δm = (c0 + c2·cov)·x."""
    rng = np.random.default_rng(3)
    rows = []
    for o in range(12):
        cov = rng.normal(0, 0.4)
        eps = rng.normal(0, 0.1)
        for t in np.linspace(-5, 15, 6):
            x = U.tilt_x(np.array([2246.0]))[0]
            y = (-1.0 + 2.0 * cov + eps) * x + rng.normal(0, 0.05)
            rows.append({"sn": f"o{o}", "phase": t, "lam_rest": 2246.0, "y": y, "err": 0.05,
                         "is_limit": False, "cov": cov})
    cal = U.fit(pd.DataFrame(rows), phase_term=False, covariate=True)
    assert abs(cal.c2 - 2.0) < 0.3 and abs(cal.c0 - (-1.0)) < 0.2 and cal.sigma_int < 0.3


def test_object_eps_recupera_desviaciones():
    rng = np.random.default_rng(3)
    cal = U.UVCalib(c0=-1.0, c1=0.0, sigma_int=1.5)
    true = {"a": -2.0, "b": 0.0, "c": 1.5}
    rows = []
    for sn, eps in true.items():
        for lam in np.repeat([1900.0, 2250.0, 2600.0], 10):
            x = float(U.tilt_x(np.array([lam]))[0])
            rows.append({"sn": sn, "lam_rest": lam, "phase": 0.0, "is_limit": False, "err": 0.05,
                         "y": (cal.c0 + eps) * x + 0.05 * rng.standard_normal()})
    est = U.object_eps(pd.DataFrame(rows), cal)
    for sn, eps in true.items():
        assert abs(est[sn] - eps) < 0.1
