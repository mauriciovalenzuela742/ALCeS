"""Eficiencia espectroscópica empírica de DES-SN5YR (`des_speceff.py`, tarea T1, 2026-12-17)."""
import os
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import des_speceff as S  # noqa: E402


def _fits(tmp_path):
    """SN 1 (tipo 1, campo C3, pico r = 20) y SN 2 (sin tipo, campo S1, pico r = 22.5)."""
    head = fits.BinTableHDU.from_columns([
        fits.Column("SNID", "16A", array=["1", "2"]), fits.Column("SNTYPE", "J", array=[1, 0]),
        fits.Column("REDSHIFT_HELIO", "E", array=[0.3, 0.5]),
        fits.Column("HOSTGAL_SPECZ", "E", array=[0.3, -9.0]),
        fits.Column("PTROBS_MIN", "J", array=[1, 5]), fits.Column("PTROBS_MAX", "J", array=[3, 6])])
    f20, f225 = 10 ** (0.4 * (27.5 - 20.0)), 10 ** (0.4 * (27.5 - 22.5))
    phot = fits.BinTableHDU.from_columns([
        fits.Column("MJD", "D", array=[1.0, 2.0, 3.0, -777.0, 1.0, 2.0]),
        fits.Column("BAND", "2A", array=["r", "r", "i", "-", "r", "r"]),
        fits.Column("FIELD", "2A", array=["C3", "C3", "C3", "", "S1", "S1"]),
        fits.Column("PHOTFLAG", "J", array=[0, 0, 0, 0, 0, 512]),       # 512 ∈ 1016: se descarta
        fits.Column("FLUXCAL", "E", array=[f20 / 2, f20, f20, 0.0, f225, 10 * f225]),
        fits.Column("FLUXCALERR", "E", array=[1.0] * 6)])
    h, p = tmp_path / "H.FITS", tmp_path / "P.FITS"
    fits.HDUList([fits.PrimaryHDU(), head]).writeto(h)
    fits.HDUList([fits.PrimaryHDU(), phot]).writeto(p)
    return str(h), str(p)


def test_tabla_de_picos(tmp_path):
    t = S.peak_table(*_fits(tmp_path)).set_index("snid")
    assert abs(t.loc["1", "m_r"] - 20.0) < 1e-4
    assert abs(t.loc["2", "m_r"] - 22.5) < 1e-4            # la época con PHOTFLAG 512 no cuenta
    assert t.loc["1", "deep"] and not t.loc["2", "deep"]
    assert t.loc["1", "typed"] and not t.loc["2", "typed"]


def test_columnas_extra_de_simulacion(tmp_path):
    h, p = _fits(tmp_path)
    t = S.peak_table(h, p, extra=("SNTYPE", "SIM_NO_EXISTE"))
    assert list(t["SNTYPE"]) == [1, 0]                      # se copian las que existen
    assert "SIM_NO_EXISTE" not in t.columns


def test_eficiencia_por_bin_con_wilson():
    t = pd.DataFrame({"m_r": [20.1, 20.2, 20.3, 20.4, 22.1], "deep": False,
                      "typed": [True, True, False, False, False]})
    e = S.efficiency(t, bins=[20.0, 21.0, 22.0, 23.0])
    b = e[(e["m_lo"] == 20.0) & (~e["deep"])].iloc[0]
    assert b["n"] == 4 and b["n_typed"] == 2 and b["eff"] == 0.5
    assert 0.0 <= b["eff_lo"] < 0.5 < b["eff_hi"] <= 1.0
    assert e[(e["m_lo"] == 22.0)]["eff"].iloc[0] == 0.0


def test_ajuste_sigmoide_recupera_parametros():
    rng = np.random.default_rng(0)
    m = rng.uniform(18, 25, 40000)
    p = S.sigmoid(m, 0.6, 22.0, 0.4)
    t = pd.DataFrame({"m_r": m, "deep": False, "typed": rng.random(m.size) < p})
    fit = S.fit_sigmoid(t).set_index("deep").loc[False]
    assert abs(fit["e0"] - 0.6) < 0.03 and abs(fit["m50"] - 22.0) < 0.05
    assert abs(fit["width"] - 0.4) < 0.05


def test_modo_spec_aplica_eficiencia():
    params = pd.DataFrame({"deep": [False, True], "e0": [1.0, 1.0], "m50": [21.0, 22.0],
                           "width": [1e-4, 1e-4]})
    m = np.array([20.0, 21.5, 21.5, 23.0])
    deep = np.array([False, False, True, True])
    sel = S.select(m, deep, params, np.random.default_rng(1))
    assert list(sel) == [True, False, True, False]


def test_bandas_con_prefijo_des(tmp_path):
    """Las simulaciones SNANA de DES nombran las bandas DES-g … DES-z (los datos, g … z)."""
    h, p = _fits(tmp_path)
    from astropy.io import fits
    d = fits.open(p)[1].data
    band = ["DES-" + b.strip() if b.strip() != "-" else "-" for b in d["BAND"]]
    cols = [fits.Column("BAND", "5A", array=band)] + [
        fits.Column(c.name, c.format, array=d[c.name]) for c in d.columns if c.name != "BAND"]
    p2 = tmp_path / "P2.FITS"
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(cols)]).writeto(p2)
    t = S.peak_table(h, str(p2)).set_index("snid")
    assert abs(t.loc["1", "m_r"] - 20.0) < 1e-4
