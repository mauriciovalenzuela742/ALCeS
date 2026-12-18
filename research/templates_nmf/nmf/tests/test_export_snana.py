import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
pytest.importorskip("scipy")
import export_snana as E  # noqa: E402


def test_units_flat_lnu_gives_expected_abs_mag():
    # L_ν constante: M_AB = −2.5 log10(L_ν / 4π(10 pc)²) − 48.6 en cualquier λ.
    wave = np.geomspace(3300, 8800, 20)
    tau = np.array([-3.0, 0.0, 3.0])
    lnu = np.full((wave.size, tau.size), 1e28)
    lam = np.arange(3300, 8801, 10.0)
    _, flam = E.sed_object(lnu, wave, tau, 1.0, 1.0, lam)
    expect = -2.5 * np.log10(1e28 / E.FOUR_PI_D2) - 48.6
    assert np.allclose(E.abs_mag(flam, lam, 5500.0), expect, atol=1e-6)
    assert np.allclose(E.abs_mag(flam, lam, 4000.0), expect, atol=1e-6)


def test_phases_are_stretched_on_each_side():
    wave = np.geomspace(3300, 8800, 5)
    tau = np.array([-10.0, 0.0, 10.0])
    lnu = np.ones((wave.size, tau.size))
    phase, _ = E.sed_object(lnu, wave, tau, 0.5, 2.0, np.array([5000.0]))
    assert np.allclose(phase, [-5.0, 0.0, 20.0])


def test_no_extension_leaves_zero_outside():
    wave = np.geomspace(3300, 8800, 5)
    lnu = np.ones((wave.size, 2))
    _, flam = E.sed_object(lnu, wave, np.array([0.0, 3.0]), 1, 1, np.array([2000.0, 5000.0]))
    assert np.all(flam[:, 0] == 0) and np.all(flam[:, 1] > 0)


def test_interp_rows_clamps():
    xp = np.array([0.0, 10.0])
    fp = np.array([[0.0, 1.0], [10.0, 3.0]])
    out = E._interp_rows(np.array([-5.0, 5.0, 20.0]), xp, fp)
    assert np.allclose(out, [[0, 1], [5, 2], [10, 3]])


def test_sed_roundtrip(tmp_path):
    phase = np.array([-2.0, 0.0, 4.5])
    lam = np.array([3000.0, 3010.0, 3020.0])
    flam = np.arange(9.0).reshape(3, 3) * 1e-3
    p = str(tmp_path / "x.SED.gz")
    E.write_sed(p, phase, lam, flam, ["prueba"])
    ph, lv, fl = E.read_sed(p)
    assert np.allclose(ph, phase) and np.allclose(lv, lam) and np.allclose(fl, flam, rtol=1e-4)


def test_sed_sin_fases_repetidas_ni_desordenadas(tmp_path):
    # SNANA aborta si una fase se repite (NLAM duplicado): se ordena y se deja la primera.
    phase = np.array([-6.0801, -6.0804, -10.0, 3.0])
    lam = np.array([3000.0, 3010.0])
    flam = np.array([[1.0, 1.0], [2.0, 2.0], [3.0, 3.0], [4.0, 4.0]]) * 1e-3
    p = str(tmp_path / "d.SED.gz")
    E.write_sed(p, phase, lam, flam, ["prueba"])
    ph, lv, fl = E.read_sed(p)
    assert np.all(np.diff(ph) > 0) and ph.size == 3
    assert np.allclose(fl[:, 0], [3e-3, 2e-3, 4e-3])        # −10, la primera de −6.080, +3


def test_v19_shape_splices_at_edges(tmp_path):
    # Un SED "V19" con F_ν ∝ λ²: la forma fuera del borde rojo debe ser (λ/8800)².
    lv = np.arange(1600.0, 11001.0, 5.0)
    ph = np.array([-10.0, 0.0, 50.0])
    fnu = (lv / 5000.0) ** 2
    flam = np.tile(fnu * E.C_AA / lv ** 2, (ph.size, 1))
    E.write_sed(str(tmp_path / "a.SED.gz"), ph, lv, flam, ["sintetico"])
    (tmp_path / "NON1A.LIST").write_text("NON1A:  1  Ic-BL  a.SED\nNON1A:  2  IIP  b.SED\n")
    lam = np.array([2000.0, 5000.0, 10000.0])
    shp = E.V19Shape(str(tmp_path), lam, (3300.0, 8800.0), smooth_aa=0, edge_trim=0)
    assert shp.files == ["a.SED"]
    s = shp(np.array([-30.0, 0.0, 100.0]))
    assert np.allclose(s[:, 2], (10000 / 8800) ** 2, rtol=1e-3)
    assert np.allclose(s[:, 0], (2000 / 3300) ** 2, rtol=1e-3)


def _rise_lnu(tau, t0=-15.0):
    # L ∝ (τ − t0)² antes del máximo (τ = 0) y caída lineal después; dos filas de λ.
    prof = np.where(tau < 0, np.clip(tau - t0, 0, None) ** 2 / t0 ** 2, np.exp(-tau / 20.0))
    return np.vstack([prof, 0.5 * prof])


def test_rise_is_zero_before_explosion_and_continuous_at_match():
    tau = np.arange(-30.0, 31.0, 3.0)
    lnu = _rise_lnu(tau)
    t_new, out = E.apply_rise(lnu, tau, -9.0, -20.0, n=2.0)
    assert np.all(np.diff(t_new) > 0)
    assert np.all(out[:, t_new <= -20.0] == 0)
    im = np.flatnonzero(np.isclose(t_new, -9.0))[0]
    assert np.allclose(out[:, im], lnu[:, tau == -9.0][:, 0])
    # justo antes de τ_m la subida tiende al valor en τ_m
    assert np.allclose(out[:, im - 1], lnu[:, tau == -9.0][:, 0] * ((-9.5 + 20) / 11) ** 2)
    # sin épocas originales anteriores a τ_m
    assert t_new[t_new < -9.0].size == 2 + np.arange(-19.5, -9.0 - 1e-6, 0.5).size


def test_tau_exp_from_slope_of_power_law():
    tau = np.arange(-30.0, 31.0, 1.0)
    lbol = _rise_lnu(tau, t0=-15.0)[0]
    tau_m, tau_exp, ok = E.rise_params(tau, lbol, n=2.0, frac=0.3)
    assert ok and tau_m < 0
    # Diferencia hacia adelante sobre (τ+15)²: sesgo de paso chico; con paso 1 d, error < 1 d.
    assert abs(tau_exp - (-15.0)) < 1.0


def test_fill_template():
    wave = np.array([2000.0, 3000.0, 4000.0, 5000.0, 6000.0])
    lnu = np.array([[9.0], [2.0], [9.0], [4.0], [9.0]])        # 9 = basura en píxeles sin soporte
    good = np.array([[False], [True], [False], [True], [False]])
    shape = np.log(np.array([[0.5], [1.0], [1.0], [1.0], [3.0]]))   # S(λ) de referencia
    out = E.fill_template(lnu, good, wave, shape)
    assert out[1, 0] == 2.0 and out[3, 0] == 4.0                    # medidos intactos
    assert np.isclose(out[0, 0], 2.0 * 0.5)                         # azul: S(2000)/S(3000)
    assert np.isclose(out[4, 0], 4.0 * 3.0)                         # rojo: S(6000)/S(5000)
    lnw = np.log(wave)                                              # interior: ln L lineal en ln λ
    assert np.isclose(np.log(out[2, 0]), np.interp(lnw[2], lnw[[1, 3]], np.log([2.0, 4.0])))
    assert np.array_equal(E.fill_template(lnu, np.ones_like(good), wave, shape), lnu)


def test_vmax_weights():
    # Dentro de un survey, 1 mag más débil = volumen 10^0.6 menor (euclídeo a z chico) = más peso.
    M = np.array([-19.0, -18.0, -19.0, -19.0])
    s = np.array(["ZTF", "ZTF", "PTF", "PTF"])
    w, v = E.vmax_weights(M, s, {"ZTF": 15.0, "PTF": 15.0}, wcap=100.0)
    assert np.isclose(w.sum(), 1.0)
    assert np.isclose(w[s == "ZTF"].sum(), 0.5) and np.isclose(w[s == "PTF"].sum(), 0.5)
    assert np.isclose(v[0] / v[1], 10 ** 0.6, rtol=0.02)
    assert np.isclose(w[1] / w[0], 10 ** 0.6, rtol=0.02)
    # tope: con wcap = 1 el peso mayor se recorta a la mediana del survey y el contraste baja
    w1, _ = E.vmax_weights(M, s, {"ZTF": 15.0, "PTF": 15.0}, wcap=1.0)
    assert 1.0 < w1[1] / w1[0] < w[1] / w[0]
    import pytest
    with pytest.raises(ValueError):
        E.vmax_weights(M, s, {"ZTF": 15.0})
    assert E.weighted_median([1, 2, 3], [0.1, 0.1, 0.8]) == 3


def test_explosion_taus_and_match_epoch(tmp_path):
    import pandas as pd
    pd.DataFrame({"sn": ["a", "b", "c"], "method": ["fit", "taddia19", "sin_datos"],
                  "t_rise_rest": [16.0, 20.0, np.nan], "t_rise_half": [8.0, 16.0, 8.0]}
                 ).to_csv(tmp_path / "explosion.csv", index=False)
    m = {"sns": np.array(["a", "b", "c"]), "stretch": np.array([[1.0, 1.0], [2.0, 1.0], [1.0, 1.0]])}
    measured, c, calib = E.explosion_taus(str(tmp_path / "explosion.csv"), m)
    assert np.isclose(c, np.median([16 / 8, 20 / 16]))
    assert measured["a"] == (-16.0, "fit") and measured["b"] == (-10.0, "taddia19")
    assert "c" not in measured and np.isclose(calib, -c * 8.0)   # t₋½ / s_sub = 8 en los tres
    tau = np.arange(-30.0, 31.0, 3.0)
    assert E.match_epoch(tau, -9.0, -20.0) == -9.0            # ya hay ≥ 2 d entre ambos
    assert E.match_epoch(tau, -9.0, -10.0) == -6.0            # se corre a la 1.ª época ≥ τ_exp + 2


def test_rise_max_caps_explosion_epoch():
    tau = np.arange(-60.0, 31.0, 1.0)
    lbol = _rise_lnu(tau, t0=-50.0)[0]          # subida muy larga: explosión en −50
    _, te_free, ok_free = E.rise_params(tau, lbol, n=2.0, frac=0.3)
    assert ok_free and te_free < -40
    tau_m, te, ok = E.rise_params(tau, lbol, n=2.0, frac=0.3, tmax=20.0)
    assert tau_m >= -18.0
    assert (not ok and np.isnan(te)) or te >= -20.0


def test_rise_fallback_when_slope_not_positive():
    tau = np.arange(-30.0, 31.0, 3.0)
    lbol = np.where(tau <= 0, 1.0, np.exp(-tau / 20.0))   # plana antes del máximo
    tau_m, tau_exp, ok = E.rise_params(tau, lbol)
    assert not ok and np.isnan(tau_exp)


def test_main_rise_none_matches_old_and_powerlaw_starts_at_zero(tmp_path):
    import json
    tau = np.arange(-30.0, 31.0, 3.0)
    wave = np.geomspace(3300, 8800, 4)
    H = np.vstack([np.tile(_rise_lnu(tau)[0] + 0.15, wave.size), np.ones(wave.size * tau.size)])
    run = tmp_path / "run"
    run.mkdir()
    np.savez(run / "nmf.npz", W=np.array([[1.0, 0.0], [2.0, 0.0]]), H=H, V=np.zeros((2, H.shape[1])),
             weights=np.ones((2, H.shape[1])), obj_weight=np.ones(2), sns=np.array(["a", "b"]),
             good=np.ones(H.shape[1], bool), t_grid=tau, wave=wave,
             stretch=np.array([[1.0, 1.0], [1.5, 1.0]]), groups=np.array(["x", "x"]),
             chi2_obj=np.ones(2))
    (run / "summary.json").write_text(json.dumps({"k": 2, "a": 0.01, "variant": "bolstretch2"}))
    for mode in ("none", "powerlaw"):
        E.main(["--run", str(run), "--extend", "none", "--rise", mode, "--out", str(tmp_path / mode),
                "--dlam", "100"])
    d0 = tmp_path / "none" / "NON1ASED.ALCES_NMF_IcBL"
    d1 = tmp_path / "powerlaw" / "NON1ASED.ALCES_NMF_IcBL"
    ph0, lam0, f0 = E.read_sed(str(d0 / "nmf_b.SED.gz"))
    m = E.load_run(str(run))
    ph_ref, f_ref = E.sed_object(E.reconstruct(m, 1), wave, tau, 1.5, 1.0, lam0)
    assert np.allclose(ph0, ph_ref, atol=1e-3) and np.allclose(f0, f_ref, rtol=1e-4)
    assert f0[0].max() > 0                                   # sin subida: flujo en la 1.ª fase
    ph1, _, f1 = E.read_sed(str(d1 / "nmf_b.SED.gz"))
    assert np.all(f1[0] == 0) and np.all(np.diff(ph1) > 0)
    p = __import__("pandas").read_csv(d1 / "params.csv")
    assert {"tau_m", "tau_exp", "t_exp_phys", "rise_fallback"} <= set(p.columns)
    assert np.allclose(p["t_exp_phys"], p["tau_exp"] * p["s_rise"], rtol=1e-3)  # csv con %.5g
    assert np.all(p["t_exp_phys"] >= -25.0 - 1e-6)                       # --rise-max por defecto
    inc = (tmp_path / "powerlaw" / "SIMGEN_INCLUDE_ALCES_NMF_IcBL.INPUT").read_text()
    t0 = float([ln for ln in inc.splitlines() if ln.startswith("GENRANGE_TREST")][0].split()[1])
    assert t0 < ph1[0]


def test_v19_placeholder_is_missing_not_zero(tmp_path):
    # Como en V19: flujo 1e-12 sobre 10250 Å. La forma debe seguir con el último valor válido.
    lv = np.arange(1600.0, 11001.0, 5.0)
    ph = np.array([0.0, 10.0])
    flam = np.tile(np.where(lv <= 10250, 1.0, 1e-12), (ph.size, 1))
    E.write_sed(str(tmp_path / "a.SED.gz"), ph, lv, flam, ["sintetico"])
    (tmp_path / "NON1A.LIST").write_text("NON1A:  1  Ic-BL  a.SED\n")
    lam = np.array([10000.0, 10200.0, 10800.0])
    s = E.V19Shape(str(tmp_path), lam, (3300.0, 8800.0), smooth_aa=0)(np.array([0.0]))
    assert np.all(s > 0.5) and np.isclose(s[0, 2], s[0, 1])


def test_reconstruct_con_h_solo_en_pixeles_buenos():
    good = np.array([[True, False], [True, True]])
    m = {"W": np.array([[2.0]]), "H": np.array([[1.0, 3.0, 4.0]]), "good": good,
         "wave": np.array([4000.0, 5000.0]), "t_grid": np.array([0.0, 1.0])}
    out = E.reconstruct(m, 0) / E.L_UNIT
    assert np.allclose(out, [[2.0, 0.0], [6.0, 8.0]])


def test_uv_tilt_vale_dm_en_2600_y_nada_sobre_lam0():
    wave = np.array([2000.0, 2600.0, 3299.0, 3300.0, 5000.0])
    lnu = np.full((wave.size, 2), 1e28)
    out = E.uv_tilt(lnu, wave, 3300.0, 0.5)
    dm = -2.5 * np.log10(out[:, 0] / 1e28)
    assert np.isclose(dm[1], 0.5)
    assert dm[0] > 0.5 and 0 < dm[2] < 0.01  # crece hacia el azul y es continua en lam0
    assert np.allclose(dm[3:], 0.0)
    assert np.allclose(E.uv_tilt(lnu, wave, 3300.0, 0.0), lnu)


def test_uv_tilt_fase_por_columna_y_constante_igual_a_uv_tilt():
    """Calibración UV dependiente de la fase (plan UV, A5, 2026-12-18)."""
    wave = np.array([2000.0, 2600.0, 3300.0, 5000.0])
    lnu = np.full((wave.size, 3), 1e28)
    dm_t = np.array([-1.0, 0.0, 0.5])
    out = E.uv_tilt_phase(lnu, wave, 3300.0, dm_t)
    dm = -2.5 * np.log10(out / 1e28)
    assert np.allclose(dm[1], dm_t) and np.allclose(dm[2:], 0.0)
    assert np.allclose(E.uv_tilt_phase(lnu, wave, 3300.0, np.full(3, 0.5)), E.uv_tilt(lnu, wave, 3300.0, 0.5))


def test_main_uv_calib_cambia_solo_bajo_3300(tmp_path):
    import json
    tau = np.arange(-30.0, 31.0, 3.0)
    wave = np.geomspace(2000, 8800, 8)
    H = np.vstack([np.tile(_rise_lnu(tau)[0] + 0.15, wave.size), np.ones(wave.size * tau.size)])
    run = tmp_path / "run"
    run.mkdir()
    np.savez(run / "nmf.npz", W=np.array([[1.0, 0.0], [2.0, 0.0]]), H=H, V=np.zeros((2, H.shape[1])),
             weights=np.ones((2, H.shape[1])), obj_weight=np.ones(2), sns=np.array(["a", "b"]),
             good=np.ones(H.shape[1], bool), t_grid=tau, wave=wave,
             stretch=np.array([[1.0, 1.0], [1.5, 1.0]]), groups=np.array(["x", "x"]),
             chi2_obj=np.ones(2))
    (run / "summary.json").write_text(json.dumps({"k": 2, "a": 0.01, "variant": "bolstretch2"}))
    cal = tmp_path / "cal.json"
    cal.write_text(json.dumps({"c0": -1.0, "c1": 0.05, "sigma_int": 0.5, "c0_err": 0.3}))
    base = ["--run", str(run), "--extend", "none", "--rise", "none", "--dlam", "100", "--uv-trust", "3300"]
    E.main(base + ["--out", str(tmp_path / "a")])
    E.main(base + ["--out", str(tmp_path / "b"), "--uv-calib", str(cal), "--uv-calib-scatter",
                   "--uv-calib-shift", "1"])
    _, lam, fa = E.read_sed(str(tmp_path / "a" / "NON1ASED.ALCES_NMF_IcBL" / "nmf_b.SED.gz"))
    _, _, fb = E.read_sed(str(tmp_path / "b" / "NON1ASED.ALCES_NMF_IcBL" / "nmf_b.SED.gz"))
    # la salida interpola entre filas de la grilla NMF: cambia hasta la primera fila ≥ 3300 Å
    hi = lam >= wave[wave >= 3300.0][0]
    assert np.allclose(fa[:, hi], fb[:, hi], rtol=1e-4)
    assert not np.allclose(fa[:, lam < 3300.0], fb[:, lam < 3300.0], rtol=1e-3)
    p = __import__("pandas").read_csv(tmp_path / "b" / "NON1ASED.ALCES_NMF_IcBL" / "params.csv")
    assert "uv_calib_eps" in p.columns


def test_uv_tilt_phase_congela_bajo_lam_floor():
    """Bajo lam_floor (sin datos) la inclinación no sigue creciendo (2026-12-18, r9lo abortaba)."""
    wave = np.array([1600.0, 2000.0, 2600.0, 3300.0])
    lnu = np.full((wave.size, 1), 1e28)
    out = E.uv_tilt_phase(lnu, wave, 3300.0, np.array([-1.0]), lam_floor=2000.0)
    dm = -2.5 * np.log10(out[:, 0] / 1e28)
    assert np.isclose(dm[0], dm[1]) and np.isclose(dm[2], -1.0) and np.isclose(dm[3], 0.0)
    free = -2.5 * np.log10(E.uv_tilt_phase(lnu, wave, 3300.0, np.array([-1.0]))[:, 0] / 1e28)
    assert free[0] < dm[0]                                   # sin piso, 1600 Å sale más brillante


def test_main_uv_calib_recorta_eps(tmp_path):
    import json
    tau = np.arange(-30.0, 31.0, 3.0)
    wave = np.geomspace(2000, 8800, 8)
    n = 40
    H = np.vstack([np.tile(_rise_lnu(tau)[0] + 0.15, wave.size), np.ones(wave.size * tau.size)])
    run = tmp_path / "run"
    run.mkdir()
    np.savez(run / "nmf.npz", W=np.column_stack([np.linspace(1, 2, n), np.zeros(n)]), H=H,
             V=np.zeros((n, H.shape[1])), weights=np.ones((n, H.shape[1])), obj_weight=np.ones(n),
             sns=np.array([f"s{i}" for i in range(n)]), good=np.ones(H.shape[1], bool), t_grid=tau,
             wave=wave, stretch=np.ones((n, 2)), groups=np.array(["x"] * n), chi2_obj=np.ones(n))
    (run / "summary.json").write_text(json.dumps({"k": 2, "a": 0.01, "variant": "bolstretch2"}))
    cal = tmp_path / "cal.json"
    cal.write_text(json.dumps({"c0": 0.0, "sigma_int": 1.0}))
    E.main(["--run", str(run), "--extend", "none", "--rise", "none", "--dlam", "200", "--uv-trust", "3300",
            "--out", str(tmp_path / "o"), "--uv-calib", str(cal), "--uv-calib-scatter", "--uv-calib-clip", "1.0"])
    p = __import__("pandas").read_csv(tmp_path / "o" / "NON1ASED.ALCES_NMF_IcBL" / "params.csv")
    assert p["uv_calib_eps"].abs().max() <= 1.0 + 1e-9 and p["uv_calib_eps"].std() > 0.3


def test_main_uv_calib_eps_de_objetos(tmp_path):
    """--uv-calib-eps-from objects: cada SED toma un ε de eps_obj, sin recorte (2026-12-18)."""
    import json
    tau = np.arange(-30.0, 31.0, 3.0)
    wave = np.geomspace(2000, 8800, 8)
    n = 40
    H = np.vstack([np.tile(_rise_lnu(tau)[0] + 0.15, wave.size), np.ones(wave.size * tau.size)])
    run = tmp_path / "run"
    run.mkdir()
    np.savez(run / "nmf.npz", W=np.column_stack([np.linspace(1, 2, n), np.zeros(n)]), H=H,
             V=np.zeros((n, H.shape[1])), weights=np.ones((n, H.shape[1])), obj_weight=np.ones(n),
             sns=np.array([f"s{i}" for i in range(n)]), good=np.ones(H.shape[1], bool), t_grid=tau,
             wave=wave, stretch=np.ones((n, 2)), groups=np.array(["x"] * n), chi2_obj=np.ones(n))
    (run / "summary.json").write_text(json.dumps({"k": 2, "a": 0.01, "variant": "bolstretch2"}))
    cal = tmp_path / "cal.json"
    pool = {"a": -3.0, "b": 0.4, "c": 1.5}
    cal.write_text(json.dumps({"c0": 0.0, "sigma_int": 1.0, "eps_obj": pool}))
    E.main(["--run", str(run), "--extend", "none", "--rise", "none", "--dlam", "200", "--uv-trust", "3300",
            "--out", str(tmp_path / "o"), "--uv-calib", str(cal), "--uv-calib-scatter",
            "--uv-calib-eps-from", "objects"])
    p = __import__("pandas").read_csv(tmp_path / "o" / "NON1ASED.ALCES_NMF_IcBL" / "params.csv")
    assert set(np.round(p["uv_calib_eps"], 6)) <= set(pool.values())
    assert (p["uv_calib_eps"] == -3.0).any()                 # sin recorte a ±clip·σ_int
