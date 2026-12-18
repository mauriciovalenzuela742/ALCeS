"""Puntos UV/ópticos sintéticos de los espectros HST de Ic-BL (`uv/build_icbl_uv_hst.py`, 2026-12-18)."""
import os
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import build_icbl_uv_hst as H  # noqa: E402

C_AA = 2.99792458e18


def _cspec(path, fnu_cgs=1e-26):
    w = np.arange(1500.0, 6000.0, 2.0)
    flam = fnu_cgs * C_AA / w ** 2
    err = 0.01 * flam
    err[w < 1800] = 10 * flam[w < 1800]                  # sin señal bajo 1800 Å
    cols = [fits.Column(n, f"{w.size}E", array=a[None, :]) for n, a in
            (("WAVELENGTH", w), ("FLUX", flam), ("ERROR", err), ("SNR", flam / err))]
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(cols)]).writeto(path)


def test_magnitudes_de_caja_de_un_espectro_plano(tmp_path):
    p = tmp_path / "s.fits"
    _cspec(p)
    d = H.points_from_spectrum(str(p), sn="x", z=0.0, ebv_mw=0.0, mjd=100.0, phase=0.0, phase_src="r8")
    m_true = -2.5 * np.log10(1e-26) - 48.6
    assert np.allclose(d["m_ab"], m_true, atol=1e-3)
    assert {"B", "V"} <= set(d["filter"]) and (d["lam_rest"] < 3300).any()


def test_bin_sin_senal_se_descarta(tmp_path):
    p = tmp_path / "s.fits"
    _cspec(p)
    d = H.points_from_spectrum(str(p), sn="x", z=0.0, ebv_mw=0.0, mjd=100.0, phase=0.0, phase_src="r8")
    assert not (d["lam_rest"] < 1800).any()
    assert (d["survey"] == "HST").all() and (~d["is_limit"]).all()
