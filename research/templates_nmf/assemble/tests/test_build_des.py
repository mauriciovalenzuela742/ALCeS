"""build_des (tarea A2, 2026-12-17): lector de DES-SN5YR (SNANA FITS HEAD/PHOT), sin red."""
import os
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import build_des as B  # noqa: E402


def _fits(tmp_path):
    """Dos SN: 101 con 2 épocas en g y r (una con flujo negativo) y 102 con 1 época."""
    head = fits.BinTableHDU.from_columns([
        fits.Column("SNID", "16A", array=["101", "102"]),
        fits.Column("RA", "D", array=[10.0, 20.0]), fits.Column("DEC", "D", array=[-5.0, -6.0]),
        fits.Column("MWEBV", "E", array=[0.1, 0.0]),
        fits.Column("REDSHIFT_HELIO", "E", array=[0.2, 0.3]),
        fits.Column("HOSTGAL_SPECZ", "E", array=[0.2, -9.0]),
        fits.Column("PTROBS_MIN", "J", array=[1, 6]), fits.Column("PTROBS_MAX", "J", array=[4, 6])])
    mjd = [100.0, 100.0, 110.0, 110.0, -777.0, 200.0]
    band = ["g", "r", "g", "r", "-", "r"]
    flux = [100.0, 1000.0, -5.0, 400.0, 0.0, 50.0]
    phot = fits.BinTableHDU.from_columns([
        fits.Column("MJD", "D", array=mjd), fits.Column("BAND", "2A", array=band),
        fits.Column("FIELD", "2A", array=["C3"] * 6),
        fits.Column("PHOTFLAG", "J", array=[0, 4096, 0, 0, 0, 0]),
        fits.Column("FLUXCAL", "E", array=flux), fits.Column("FLUXCALERR", "E", array=[10.0] * 6)])
    h, p = tmp_path / "H.FITS", tmp_path / "P.FITS"
    fits.HDUList([fits.PrimaryHDU(), head]).writeto(h)
    fits.HDUList([fits.PrimaryHDU(), phot]).writeto(p)
    return str(h), str(p)


def test_lee_fotometria_des_sintetica(tmp_path):
    h, p = _fits(tmp_path)
    s, ph = B.read_des(h, p, snids=["101"])
    assert list(s["snid"]) == ["101"] and len(ph) == 4
    r0 = ph[(ph["band"] == "desr") & (ph["mjd"] == 100.0)].iloc[0]
    assert abs(r0["mag_ab"] - (27.5 - 2.5 * np.log10(1000.0))) < 1e-6
    assert abs(r0["mag_err"] - 1.0857362 * 10.0 / 1000.0) < 1e-6
    neg = ph[(ph["band"] == "desg") & (ph["mjd"] == 110.0)].iloc[0]
    assert neg["is_limit"] and np.isnan(neg["mag_ab"])


def test_extincion_y_fase_respecto_del_pico_en_r(tmp_path):
    h, p = _fits(tmp_path)
    s, ph = B.read_des(h, p, snids=["101"])
    g = ph[(ph["band"] == "desg") & (ph["mjd"] == 100.0)].iloc[0]
    assert abs(g["a_mw"] - B.R_DECAM["g"] * 0.1) < 1e-6
    assert abs(g["mag_ab_mwcorr"] - (g["mag_ab"] - g["a_mw"])) < 1e-9
    assert s["mjd_peak_r"].iloc[0] == 100.0                 # máximo flujo en r
    assert set(ph["phase_obs"]) == {0.0, 10.0}
    assert s["z_src"].iloc[0] == "host_specz"


def test_snid_desde_ref():
    assert B.snid_from_ref("DES-SN5YR SNID=1281880; Rochester SLSN-I") == "1281880"
    assert B.snid_from_ref("sin snid") is None


def test_ningun_objeto_des_en_entrenamiento(tmp_path):
    (tmp_path / "objects.csv").write_text("sn,survey\nSN2020abc,ZTF\nDES15S2nr,DES\n")
    over = B.training_overlap(["DES15S2nr", "DES13C2bxd"], [str(tmp_path / "objects.csv")])
    assert over == {"DES15S2nr"}
    assert B.training_overlap(["DES13C2bxd"], [str(tmp_path / "objects.csv")]) == set()
