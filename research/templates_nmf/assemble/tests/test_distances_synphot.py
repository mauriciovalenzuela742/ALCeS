"""Tests de distancias, luminosidades y fotometría sintética (sin descargas).

    python -m pytest research/templates_nmf/assemble/tests -q
"""
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import distances as D  # noqa: E402
import spec_synphot as S  # noqa: E402


# --- distancias -----------------------------------------------------------------------------

def test_z_cmb_hacia_el_apex_y_el_antiapex():
    z = 0.01
    up = D.z_cmb(z, D.APEX_RA, D.APEX_DEC)
    down = D.z_cmb(z, D.APEX_RA + 180.0, -D.APEX_DEC)
    dz = D.V_CMB / D.C_KMS
    assert up == pytest.approx((1 + z) / (1 - dz) - 1, rel=1e-9)
    assert down == pytest.approx((1 + z) / (1 + dz) - 1, rel=1e-9)
    assert down < z < up


def test_dl_bajo_z_es_cz_sobre_h0():
    z = 1e-3
    assert D.dl_mpc(z)[0] == pytest.approx(D.C_KMS * z / D.H0, rel=2e-3)


def test_dl_contra_valor_de_referencia():
    # astropy FlatLambdaCDM(H0=70, Om0=0.315).luminosity_distance(0.05) = 222.164 Mpc
    assert D.dl_mpc(0.05)[0] == pytest.approx(222.164, rel=1e-4)


def test_lnu_factor():
    # mu = 30 -> 10 Mpc; L = 4π d² f / (1+z)
    d_cm = 1e7 * D.PC_CM
    assert D.lnu_factor(30.0, 0.0) == pytest.approx(4 * math.pi * d_cm ** 2 * 1e-29, rel=1e-12)
    assert D.lnu_factor(30.0, 1.0) == pytest.approx(D.lnu_factor(30.0, 0.0) / 2.0)


def test_mu_err_pec():
    assert D.mu_err_pec(0.01) == pytest.approx(5 / math.log(10) * 300 / (D.C_KMS * 0.01))


def _parts(rows):
    cols = ["sn_name", "alt_names", "source_id", "ra", "dec", "dist_mod", "dist_mod_err",
            "dist_method", "dist_ref"]
    return pd.DataFrame([dict(zip(cols, r)) for r in rows], columns=cols).fillna("")


def test_assign_flujo_de_hubble_independiente_y_faltante():
    smp = {"m": pd.DataFrame({"sn": ["2001a", "2002b", "2003c"],
                              "z_helio": [0.03, 0.004, 0.005]})}
    parts = _parts([
        ("SN 2002b", "", "cat1", "", "", "30.10", "0.20", "independent", "TF; X+20"),
        ("SN 2002b", "", "cat2", "", "", "30.30", "0.05", "independent", "TRGB; Y+21"),
        ("SN 2001a", "", "cat3", "10.0", "-5.0", "", "", "", ""),
    ])
    d = D.assign(smp, parts).set_index("sn")
    assert d.loc["2001a", "dist_method"] == "hubble_flow" and d.loc["2001a", "z_cmb_from_pos"]
    assert d.loc["2002b", "dist_method"] == "independent"
    assert d.loc["2002b", "mu"] == pytest.approx(30.30)  # gana el de menor error
    assert d.loc["2003c", "dist_status"] == "falta_independiente"


# --- fotometría sintética -------------------------------------------------------------------

def test_band_fnu_de_un_espectro_plano_en_fnu():
    wave = np.linspace(3000.0, 9000.0, 3001)
    fnu = 3.0e-27
    flam = fnu * S.C_AA / wave ** 2
    for lo, hi in S.TOPHAT.values():
        assert S.band_fnu(wave, flam, lo, hi) == pytest.approx(fnu, rel=1e-4)


def test_band_fnu_sin_cobertura_completa():
    wave = np.linspace(4000.0, 6000.0, 500)
    assert math.isnan(S.band_fnu(wave, np.ones_like(wave), *S.TOPHAT["u"]))


def test_unit_status():
    assert S.unit_status("erg/cm2/s/A") == "ok"
    assert S.unit_status("") == "assumed"
    assert S.unit_status("COUNTS") == "bad"
    assert S.unit_status("DU/PIXEL") == "bad"
