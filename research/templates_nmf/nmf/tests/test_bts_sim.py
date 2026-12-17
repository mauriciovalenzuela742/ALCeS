"""Simulación semianalítica de BTS (`bts_sim.py`, 2026-12-06), con una biblioteca sintética."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import bts_sim as B  # noqa: E402
import synphot_filters as SP  # noqa: E402

M_ABS = -19.0


def _library(tmp_path, magoff=0.0, magsmear=0.0):
    lam = np.arange(1500.0, 12000.0, 10.0)
    f = SP.F0_AB * SP.C_AA / lam ** 2 * 10 ** (-0.4 * M_ABS)       # f_ν constante, M_AB = −19
    with open(tmp_path / "a.SED", "w") as fh:
        for ph in (-10.0, 0.0, 10.0):
            amp = 1.0 if ph == 0 else 0.5
            for l, v in zip(lam, f * amp):
                fh.write(f"{ph} {l} {v:.6e}\n")
    (tmp_path / "NON1A.LIST").write_text("NON1A: 1 Ic-BL a.SED\n")
    inc = tmp_path / "inc.INPUT"
    inc.write_text(f"NON1A: 1 1.0 {magoff} {magsmear} 35 ## Ic-BL fake\n")
    filt = {"g": (np.linspace(4100, 5500, 200), np.ones(200)),
            "r": (np.linspace(5600, 7200, 200), np.ones(200))}
    return B.load_library(str(tmp_path), str(inc), filt)


def test_pico_y_color_de_una_fuente_plana(tmp_path):
    lib, tabs = _library(tmp_path)
    i = np.searchsorted(B.ZGRID, 0.1)
    z = B.ZGRID[i]
    assert abs(tabs[0, 0, i] - (M_ABS - 2.5 * np.log10(1 + z))) < 1e-3     # pico en r
    assert abs(tabs[0, 2, i]) < 1e-3                                      # g − r = 0


def test_corte_de_magnitud_y_m_recuperado(tmp_path):
    lib, tabs = _library(tmp_path, magoff=0.5, magsmear=0.3)
    sim = B.simulate(lib, tabs, [1.0], 300000, np.random.default_rng(0))
    s = sim[sim["sel"]]
    assert len(s) > 100 and (s["m_r"] <= B.MLIM_BTS).all()
    # M_r = M + MAGOFF + ruido − 2.5 log(1+z): en promedio M + 0.5
    resid = s["M_r"] + 2.5 * np.log10(1 + s["z"]) - M_ABS
    assert abs(sim["M_r"].add(2.5 * np.log10(1 + sim["z"])).sub(M_ABS).mean() - 0.5) < 0.02
    assert resid.mean() < 0.5                     # sesgo de Malmquist: las seleccionadas brillan más


def test_pico_muestreado_es_mas_debil_y_converge():
    ph = np.arange(-20.0, 40.0, 1.0)
    m = 0.05 * np.abs(ph)                                    # pico en 0, 0.05 mag/día
    assert abs(B.sampled_peak(ph, m, 0.01)) < 1e-3
    p3 = B.sampled_peak(ph, m, 3.0)
    assert 0.0 < p3 <= 0.05 * 1.5 + 1e-9                     # a lo más medio paso del pico


def test_magsmear_recortado(tmp_path):
    lib, tabs = _library(tmp_path, magsmear=1.0)
    sim = B.simulate(lib, tabs, [1.0], 50000, np.random.default_rng(1), clip=3.0)
    resid = sim["M_r"] + 2.5 * np.log10(1 + sim["z"]) - M_ABS
    assert resid.abs().max() <= 3.0 + 1e-6


def test_pesos_nobts_quitan_sed(tmp_path):
    lib = pd.DataFrame({"name": ["ZTF1", "PTF2"], "wgt": [0.5, 0.5]})
    w = B.library_weights(lib, "wgt-nobts", bts_names={"ZTF1"})
    assert list(w) == [0.0, 0.5]


def test_entradas_por_clase():
    """--class (nmf-clases, 2026-12-17): la muestra y las subclases salen de classes.yaml; sin clase,
    las de Ic-BL de siempre."""
    d = B.class_inputs(None)
    assert d["sample"] == B.SAMPLE and d["phot"] == B.PHOT and d["subclasses"] == ["Ic-BL"]
    ic = B.class_inputs("ic")
    assert ic["subclasses"] == ["Ic"] and ic["label"] == "Ic"
    assert ic["sample"].endswith(os.path.join("assemble", "out", "ztf_ic", "sample.csv"))
    assert B.class_inputs("icbl")["sample"] == os.path.normpath(B.SAMPLE)
