"""Colores griz de DES predichos por una biblioteca NON1ASED (`des_colors.py`, tarea T2, 2026-12-17)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import des_colors as D  # noqa: E402
import synphot_filters as SP  # noqa: E402

M_ABS = -19.0
FILT = {"desg": (np.linspace(4100, 5500, 200), np.ones(200)),
        "desr": (np.linspace(5600, 7200, 200), np.ones(200)),
        "desi": (np.linspace(7000, 8500, 200), np.ones(200))}


def _library(tmp_path, slope=0.0, lam_max=12000.0):
    """Una SED con f_ν constante; la magnitud cambia `slope` mag/día con la fase."""
    lam = np.arange(1500.0, lam_max, 10.0)
    f = SP.F0_AB * SP.C_AA / lam ** 2 * 10 ** (-0.4 * M_ABS)
    with open(tmp_path / "a.SED", "w") as fh:
        for ph in np.arange(-20.0, 61.0, 1.0):
            amp = 10 ** (-0.4 * slope * ph)
            for l, v in zip(lam, f * amp):
                fh.write(f"{ph} {l} {v:.6e}\n")
    (tmp_path / "NON1A.LIST").write_text("NON1A: 1 Ic-BL a.SED\n")
    inc = tmp_path / "inc.INPUT"
    inc.write_text("NON1A: 1 1.0 0.0 0.0 35 ## Ic-BL fake\n")
    return str(tmp_path), str(inc)


def test_colores_sed_plano_son_cero(tmp_path):
    sed_dir, inc = _library(tmp_path)
    for z in (0.1, 0.4):
        t = D.template_mags(sed_dir, inc, FILT, z, [0.0, 10.0])
        m = t.pivot_table(index="phase_obs", columns="band", values="m")
        assert np.allclose(m["desg"] - m["desr"], 0.0, atol=1e-3)
        assert np.allclose(m["desr"] - m["desi"], 0.0, atol=1e-3)


def test_fase_en_reposo(tmp_path):
    sed_dir, inc = _library(tmp_path, slope=0.1)
    t = D.template_mags(sed_dir, inc, FILT, 1.0, [10.0])
    m0 = D.template_mags(sed_dir, inc, FILT, 1.0, [0.0])
    d = t[t["band"] == "desr"]["m"].iloc[0] - m0[m0["band"] == "desr"]["m"].iloc[0]
    assert abs(d - 0.1 * 5.0) < 1e-3                 # 10 d observados = 5 d en reposo a z = 1


def test_banda_fuera_de_rango_es_nan(tmp_path):
    sed_dir, inc = _library(tmp_path, lam_max=6000.0)
    t = D.template_mags(sed_dir, inc, FILT, 0.0, [0.0])
    assert np.isnan(t[t["band"] == "desi"]["m"]).all()
    assert np.isfinite(t[t["band"] == "desg"]["m"]).all()


def test_fase_fuera_del_template_es_nan(tmp_path):
    sed_dir, inc = _library(tmp_path)
    t = D.template_mags(sed_dir, inc, FILT, 0.0, [200.0])
    assert np.isnan(t["m"]).all()


def test_colores_observados_empareja_epocas_cercanas():
    ph = pd.DataFrame({"name": "x", "phase_obs": [0.0, 0.5, 5.0, 9.0],
                       "band": ["desg", "desr", "desg", "desr"],
                       "mag": [20.0, 20.3, 20.5, 21.0], "err": [0.03, 0.04, 0.05, 0.05]})
    c = D.observed_colors(ph, pairs=[("desg", "desr")], dt=1.5)
    assert len(c) == 1                                 # 5.0 y 9.0 están a más de 1.5 d
    assert abs(c["obs"].iloc[0] - (-0.3)) < 1e-9
    assert abs(c["err"].iloc[0] - 0.05) < 1e-9


def test_pull_con_cuantiles_ponderados():
    pred = pd.DataFrame({"sed": ["a", "b", "c"], "w": [0.0, 1.0, 0.0],
                         "color": [-5.0, 0.2, 5.0]})
    med, p16, p84 = D.weighted_quantiles(pred["color"], pred["w"], [0.5, 0.16, 0.84])
    assert med == p16 == p84 == 0.2                    # todo el peso en b
    r = D.pull(obs=0.5, err=0.1, med=0.2, p16=0.1, p84=0.3)
    assert abs(r - 0.3 / np.hypot(0.1, 0.1)) < 1e-9
