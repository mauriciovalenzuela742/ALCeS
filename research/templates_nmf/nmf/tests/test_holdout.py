"""SN retenidas (`holdout.py`, 2026-12-06): particiones, estiramiento fijo y residuos, sin gpimg."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import holdout  # noqa: E402


def _objects(n_ztf=23, n_ptf=12):
    rows = [{"sn": f"Z{i}", "survey": "ZTF", "bands": "ztfg;ztfr", "in_bolstretch2": True}
            for i in range(n_ztf)]
    rows += [{"sn": f"P{i}", "survey": "PTF", "bands": "B;g;r;i", "in_bolstretch2": True}
             for i in range(n_ptf)]
    rows += [{"sn": "X", "survey": "ZTF", "bands": "ztfg", "in_bolstretch2": False}]
    return pd.DataFrame(rows)


def test_split_disjunto_estratificado_y_parejo():
    f = holdout.split(_objects(), "bolstretch2", n_folds=5, seed=3)
    assert "X" not in set(f["sn"])                       # fuera de la variante
    assert f["sn"].is_unique and set(f["fold"]) == set(range(5))
    size = f.groupby("fold").size()
    assert size.max() - size.min() <= 1                  # 35 objetos -> 7 por partición
    per = pd.crosstab(f["stratum"], f["fold"])
    assert (per.max(axis=1) - per.min(axis=1) <= 1).all()
    g = holdout.split(_objects(), "bolstretch2", n_folds=5, seed=3)
    assert f.equals(g)                                   # reproducible


def test_estiramiento_con_referencia_fija():
    ok = SimpleNamespace(peaks={"bol": (0.0, 0.1, ""), "bol_width": (20.0, 15.0)})
    sin = SimpleNamespace(peaks={"bol": (0.0, 0.1, ""), "bol_width": (np.nan, 60.0)})
    mal = SimpleNamespace(peaks={"bol": (np.nan, np.nan, "sin máximo"), "bol_width": (1.0, 1.0)})
    holdout.fixed_stretch([ok, sin, mal], {"t_rise_half_ref": 10.0, "t_dec_half_ref": 15.0},
                          rise=True, lim=(0.5, 2.0))
    assert ok.stretch_rise == 2.0 and ok.stretch == 1.0
    assert sin.stretch_rise == 1.0 and sin.stretch == 2.0   # 60/15 = 4 acotado a 2
    assert not hasattr(mal, "stretch")


def _grid_and_basis():
    lnw = np.log(np.geomspace(3000, 9000, 12))
    t = np.arange(-30, 91, 3.0)
    L, T = np.meshgrid(lnw, t, indexing="ij")
    h1 = np.exp(-0.5 * (T / 15.0) ** 2) * (1 + 0.2 * (L - L.mean()))
    h2 = np.exp(-0.5 * ((T - 20) / 30.0) ** 2) * np.exp(-(L - lnw[0]))
    return lnw, t, np.array([h1, h2])


def test_residuos_cero_si_el_objeto_es_combinacion_de_h():
    lnw, t, Hf = _grid_and_basis()
    rng = np.random.default_rng(0)
    n = 60
    pts = {"t": rng.uniform(-25, 85, n), "lnw": rng.choice(lnw[1:-1], n),
           "band": np.array(["g", "r", "i"])[rng.integers(0, 3, n)]}
    A, ok = holdout.photcv.interp_components(Hf, lnw, t, pts["lnw"], pts["t"])
    pts["y"] = A @ np.array([2.0, 0.5])
    pts["err"] = 0.001 * pts["y"].max() * np.ones(n)
    d = holdout.test_residuals(Hf, lnw, t, pts)
    m = holdout.to_mag(d)
    assert len(m) > 20 and np.abs(m["dmag"]).max() < 0.01
    # "mejor SED única": con un objeto que es solo la componente 1, elige esa componente.
    pts["y"] = 3.0 * A[:, 1]
    s = holdout.test_residuals(Hf, lnw, t, pts, single=True)
    assert (s["component"] == 1).all()
    assert np.abs(holdout.to_mag(s)["dmag"]).max() < 0.01


def test_khakpash_recupera_amplitud_y_desplazamiento():
    tt = np.arange(-15.0, 50.0, 0.5)
    tmpl = {"g": (tt, -0.03 * tt ** 2 / (1 + 0.1 * np.abs(tt))),
            "rp": (tt, -0.02 * tt ** 2 / (1 + 0.1 * np.abs(tt)))}
    t = np.concatenate([np.arange(-10.0, 40.0, 1.3), np.arange(-8.0, 40.0, 1.7)])
    band = np.array(["ztfg"] * 39 + ["ztfr"] * 29)
    shift = np.where(band == "ztfg", 2.0, 4.5)
    amp = np.where(band == "ztfg", 3.0, 5.0)
    y = np.array([a * 10 ** (0.4 * np.interp(ti - s, *tmpl[{"ztfg": "g", "ztfr": "rp"}[b]]))
                  for a, s, ti, b in zip(amp, shift, t, band)])
    pts = {"t": t, "band": band, "y": y, "err": 0.01 * y, "lnw": np.full(t.size, np.log(5000.0))}
    d = holdout.khakpash_residuals(tmpl, pts)
    assert d is not None and len(d) > 20
    assert np.abs(holdout.to_mag(d)["dmag"]).max() < 0.01
    pts["band"] = np.array(["atlaso"] * t.size)          # banda que Khakpash no cubre
    assert holdout.khakpash_residuals(tmpl, pts) is None


def test_particion_igual_en_tabla_y_en_puntos_alineados():
    rng = np.random.default_rng(2)
    mjd = np.round(rng.uniform(59000, 59060, 40), 1)
    mjd[5] = mjd[6]                                       # empate en el tiempo
    band = np.array(["ztfg", "ztfr"])[rng.integers(0, 2, 40)]
    band[5] = band[6]
    flux = rng.uniform(10, 100, 40)
    a = holdout.split_tb(mjd, band, flux)
    # τ monótona en mjd (estiramiento distinto antes y después), L = flujo × constante
    tau = (mjd - 59030.0) / 1.05
    tau = np.where(tau < 0, tau / 0.8, tau / 1.3)
    b = holdout.split_tb(tau, band, 3.7 * flux)
    assert (a == b).all()


def test_drop_test_rows_solo_quita_fotometria_de_prueba():
    ph = pd.DataFrame({"sn": ["A"] * 6 + ["B"] * 3,
                       "mjd": [1, 2, 3, 4, 2, 2, 1, 2, 3.0],
                       "band": ["g", "g", "g", "g", "spec", "spec", "r", "r", "r"],
                       "fnu_ujy": [1, 2, 3, 4, 5, 6, 1, 2, 3.0],
                       "origin": ["phot"] * 4 + ["spec"] * 2 + ["phot"] * 3})
    out = holdout.drop_test_rows(ph)
    assert (out["origin"] == "spec").sum() == 2
    assert list(out.loc[out["sn"] == "A", "mjd"].iloc[:2]) == [1, 3]
    assert list(out.loc[out["sn"] == "B", "mjd"]) == [1, 3]


def test_ccm_valores_de_referencia():
    r = holdout.ccm_alav(np.array([4400.0, 5500.0, 9000.0]))
    assert abs(r[1] - 1.0) < 0.02 and 1.25 < r[0] < 1.4 and 0.4 < r[2] < 0.55


def test_libertad_comun_recupera_corrimiento_estiramiento_y_polvo():
    lnw, t, Hf = _grid_and_basis()
    rng = np.random.default_rng(4)
    n = 80
    tau = rng.uniform(-20, 70, n)
    pts = {"t": tau, "lnw": rng.choice(lnw[1:-1], n),
           "band": np.array(["g", "r", "i"])[rng.integers(0, 3, n)]}
    dt, sr, sd, ebv = 2.0, 0.85, 1.2, 0.2
    tt = np.where(tau - dt < 0, (tau - dt) / sr, (tau - dt) / sd)
    A, ok = holdout.photcv.interp_components(Hf, lnw, t, pts["lnw"], tt)
    red = 10 ** (-0.4 * 3.1 * ebv * holdout.ccm_alav(np.exp(pts["lnw"])))
    pts["y"] = (A @ np.array([2.0, 0.5])) * red
    pts["err"] = 1e-3 * pts["y"].max() * np.ones(n)
    keep = ok & (pts["y"] > 0)
    pts = {k: v[keep] for k, v in pts.items()}
    d = holdout.free_residuals(Hf, lnw, t, pts)
    assert d is not None
    assert (d["free_dt"].iloc[0], d["free_sr"].iloc[0], d["free_sd"].iloc[0],
            d["free_ebv"].iloc[0]) == (dt, sr, sd, ebv)
    assert np.abs(holdout.to_mag(d)["dmag"]).max() < 0.01


def test_to_mag_filtra_snr_y_modelo_no_positivo():
    d = pd.DataFrame({"y": [10.0, 10.0, 1.0, 10.0], "err": [1.0, 1.0, 1.0, 1.0],
                      "model": [10.0, 0.0, 1.0, 20.0], "t": [0.0, 0.0, 0.0, 50.0]})
    m = holdout.to_mag(d)
    assert len(m) == 2
    assert np.isclose(m["dmag"].iloc[1], -2.5 * np.log10(2.0))
    assert list(m["phase_bin"]) == ["máximo", "cola"]
