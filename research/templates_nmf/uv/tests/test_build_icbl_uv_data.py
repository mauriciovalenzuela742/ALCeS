"""Catálogo de datos UV de Ic-BL (`uv/build_icbl_uv_data.py`, tarea A1 del plan UV, 2026-12-18)."""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import build_icbl_uv_data as B  # noqa: E402

SOUSA = """# SNxx magnitudes from Swift UVOT
#filter MJD Mag MagErr 3SigMagLim 0.98SatLim
UVM2     57535.7728  17.723   0.099  20.018  11.088   0.729   0.066  3.0  0.0110     635.22   10390.98
UVM2     57545.0000  NULL     NULL   19.500  11.088   0.729   0.066  3.0  0.0110     635.22   10390.98
V        57535.8000  15.000   0.050  18.000  11.088   0.729   0.066  3.0  0.0110     635.22   10390.98
V        57540.0000  14.500   0.050  18.000  11.088   0.729   0.066  3.0  0.0110     635.22   10390.98
"""


def test_lee_sousa_con_errores_y_cotas(tmp_path):
    f = tmp_path / "x.dat"
    f.write_text(SOUSA)
    d = B.read_sousa_full(str(f))
    assert len(d) == 4
    det = d[(d["filter"] == "UVM2") & (~d["is_limit"])].iloc[0]
    assert abs(det["mag"] - 17.723) < 1e-9 and abs(det["err"] - 0.099) < 1e-9
    lim = d[(d["filter"] == "UVM2") & (d["is_limit"])].iloc[0]
    assert np.isnan(lim["mag"]) and abs(lim["lim"] - 19.5) < 1e-9


def test_ab_y_vialactea(tmp_path):
    f = tmp_path / "x.dat"
    f.write_text(SOUSA)
    d = B.points_from_sousa(str(f), sn="SNxx", z=0.0, ebv_mw=0.1, phase_ref=("vpeak", None))
    v = d[(d["filter"] == "V") & (d["mjd"] == 57535.8)].iloc[0]
    a_v = float(B.a_lambda(np.array([B.LEFF["V"]]), 0.1)[0])
    assert abs(v["m_ab"] - (15.0 + B.AB_MINUS_VEGA["V"] - a_v)) < 1e-9
    lim = d[d["is_limit"]].iloc[0]
    assert np.isnan(lim["m_ab"]) and lim["lim_ab"] > 19.5          # cota en AB, corregida


def test_fase_desde_el_maximo_en_v(tmp_path):
    f = tmp_path / "x.dat"
    f.write_text(SOUSA)
    d = B.points_from_sousa(str(f), sn="SNxx", z=1.0, ebv_mw=0.0, phase_ref=("vpeak", None))
    # máximo en V (más brillante) en MJD 57540; fase en reposo = Δt / (1+z)
    uv = d[(d["filter"] == "UVM2") & (~d["is_limit"])].iloc[0]
    assert abs(uv["phase"] - (57535.7728 - 57540.0) / 2.0) < 1e-6
    assert d["phase_src"].iloc[0] == "vpeak"


def test_fase_desde_r8(tmp_path):
    f = tmp_path / "x.dat"
    f.write_text(SOUSA)
    obj = pd.Series({"z": 0.0, "t0_mjd": 57530.0, "t_peak_bol": 5.0})
    d = B.points_from_sousa(str(f), sn="SNxx", z=0.0, ebv_mw=0.0, phase_ref=("r8", obj))
    v = d[(d["filter"] == "V") & (d["mjd"] == 57540.0)].iloc[0]
    assert abs(v["phase"] - (57540.0 - 57530.0 - 5.0)) < 1e-9
    assert abs(v["lam_rest"] - B.LEFF["V"]) < 1e-9
