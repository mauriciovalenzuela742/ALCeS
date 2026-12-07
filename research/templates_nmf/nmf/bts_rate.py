"""Tasa de Ic-BL implicada por los conteos de ZTF BTS para cada biblioteca, anclada a las SN Ia
(2026-12-06, revisión ronda 1: EIC W3, DA M3).

Por qué: "a tasa fija" no basta; la tasa y la función de luminosidad se miden juntas. BTS clasifica
Ic-BL y Ia con la misma selección y en el mismo período, así que el área × tiempo efectivo se cancela:

    R_IcBL / R_Ia = (N_IcBL / N_Ia) × V_sel,Ia / V_sel,IcBL ,

con V_sel = ∫ P_sel(z) (dV/dz) (1+z)^(α−1) dz (volumen efectivo por unidad de tasa local). Cada
biblioteca implica su propia tasa; calibrada así, el número de detecciones en LSST es ∝ R × ε, y el
cociente entre bibliotecas ya no supone una tasa común.

Supuestos (declarados en la salida): Ia con M_r ~ N(M_Ia, σ_Ia) y SED plana en f_ν (corrección K
≈ −2.5 log(1+z) en el pico; z ≲ 0.1), corte ≤ 18.5 en r; tasa local de Ia R_Ia (parámetro); conteos
de todas las subclases de Ia y de Ic-BL del catálogo BTS local (incluye los pocos más débiles que
18.5, en la misma proporción para ambas clases si la completitud es parecida).

Uso:
    python nmf/bts_rate.py --lib V19 <dir> <include> wgt --lib NMF <dir> <include> vmax \
        --objects objects.csv --eff V19=4.19 NMF=2.02 --out nmf/out/bts_rate
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bts_sim as B  # noqa: E402
import export_snana as E  # noqa: E402
import synphot_filters as SP  # noqa: E402

IA_CLASSES = ("Ia", "Ia-91T", "Ia-91bg", "Ia-other")
H70 = 0.7


def cc_s15(z, scale=1.0, h=H70):
    """Tasa CC_S15 de SNANA (snlc_sim.c: k·h²·MD14(A=0.015, B=1.5, C=5, D=6.1)), año⁻¹ Mpc⁻³."""
    z1 = 1.0 + np.asarray(z, float)
    return scale * 0.0091 * h * h * 0.015 * z1 ** 5.0 / (1.0 + (z1 / 1.5) ** 6.1)


def gen_volume(zmin, zmax, alpha):
    """∫ (dV/dz) (1+z)^(α−1) dz en Mpc³ (todo el cielo), la medida con la que `bts_sim` sortea z."""
    zt, dc, _ = E._comoving_table()
    zf = np.linspace(zmin, zmax, 4000)
    d = np.interp(zf, zt, dc)
    ez = np.sqrt(E.OM * (1 + zf) ** 3 + 1 - E.OM)
    dvdz = 4 * np.pi * d ** 2 * (E.C_KMS / E.H0) / ez
    return float(np.trapezoid(dvdz * (1 + zf) ** (alpha - 1), zf))


def vsel_gaussian(m0, sigma, mlim=B.MLIM_BTS, alpha=1.5, zmax=0.3, n=400000, seed=0, a_r=None):
    """V_sel de una clase con M_r ~ N(m0, σ) y SED plana en f_ν."""
    rng = np.random.default_rng(seed)
    z = B.draw_z(n, rng, 0.003, zmax, alpha)
    zt, _, mut = E._comoving_table()
    mu = np.interp(z, zt[1:], mut[1:])
    m = m0 + sigma * rng.normal(size=n) + mu - 2.5 * np.log10(1 + z)
    if a_r is not None and len(a_r):
        m = m + a_r[rng.integers(0, len(a_r), n)]
    return float((m <= mlim).mean()) * gen_volume(0.003, zmax, alpha)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", nargs=4, action="append", required=True,
                    metavar=("LABEL", "SED_DIR", "INCLUDE", "PESOS"))
    ap.add_argument("--objects", default=None)
    ap.add_argument("--eff", nargs="*", default=[], help="LABEL=eficiencia_% en LSST (WFD)")
    ap.add_argument("--ia-m", type=float, default=-19.2, help="M_r medio de Ia en el pico")
    ap.add_argument("--ia-sigma", type=float, default=0.4)
    ap.add_argument("--ia-rate", type=float, default=2.35e-5, help="R_Ia(z≈0) [año⁻¹ Mpc⁻³]")
    ap.add_argument("--alpha", type=float, default=2.7)
    ap.add_argument("--n", type=int, default=2000000)
    ap.add_argument("--cadence", type=float, default=3.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    bts = pd.read_csv(B.BTS, dtype=str)
    n_icbl = int((bts["subclass"] == "Ic-BL").sum())
    n_ia = int(bts["subclass"].isin(IA_CLASSES).sum())
    names = set(bts.loc[bts["subclass"] == "Ic-BL", "sn_name"])
    obs = B.observed(pd.read_csv(B.SAMPLE, dtype={"sn": str}), pd.read_csv(B.PHOT, dtype={"sn": str}),
                     names)
    mw = obs[["a_g", "a_r"]].dropna().to_numpy()
    v_ia = vsel_gaussian(a.ia_m, a.ia_sigma, a_r=mw[:, 1] if len(mw) else None)
    v_ia_lo = vsel_gaussian(a.ia_m + 0.2, a.ia_sigma, a_r=mw[:, 1] if len(mw) else None)
    v_ia_hi = vsel_gaussian(a.ia_m - 0.2, a.ia_sigma, a_r=mw[:, 1] if len(mw) else None)
    filters = {b: SP.read_filter(os.path.join(B.FILTER_DIR, f"ztf-{b}.txt")) for b in "gr"}
    objects = pd.read_csv(a.objects, dtype={"sn": str}) if a.objects else None
    eff = {k: float(v) for k, v in (e.split("=") for e in a.eff)}
    vgen = gen_volume(B.ZGRID[0], B.ZGRID[-1], a.alpha)
    rows = []
    for label, sed_dir, include, mode in a.lib:
        lib, tabs = B.load_library(sed_dir, include, filters, cadence=a.cadence)
        w = B.library_weights(lib, mode, objects, names)
        sim = B.simulate(lib, tabs, w, a.n, np.random.default_rng(0), mw,
                         alpha=a.alpha)
        v = float(sim["sel"].mean()) * vgen
        ratio = (n_icbl / n_ia) * v_ia / v
        # Fracciones de la LF volumétrica (z < 0.1, donde M_r en la banda observada ≈ en reposo) en
        # los intervalos de O'Dwyer et al. (2026): M_r < −19 y −19 ≤ M_r < −18.5.
        lf = sim.loc[sim["z"] < 0.1, "M_r"].dropna().to_numpy()
        f_b1, f_b2 = float((lf < -19).mean()), float(((lf >= -19) & (lf < -18.5)).mean())
        rows.append({"biblioteca": label, "pesos": mode, "V_sel_Mpc3": v,
                     "R_IcBL_implicada_Gpc3": ratio * a.ia_rate * 1e9,
                     "R(M<-19)_Gpc3": f_b1 * ratio * a.ia_rate * 1e9,
                     "R(-19<=M<-18.5)_Gpc3": f_b2 * ratio * a.ia_rate * 1e9,
                     "rango_por_M_Ia_pm0.2": f"{(n_icbl / n_ia) * v_ia_lo / v * a.ia_rate * 1e9:.0f}"
                                             f"–{(n_icbl / n_ia) * v_ia_hi / v * a.ia_rate * 1e9:.0f}",
                     "R_IcBL/R_ELAsTiCC": ratio * a.ia_rate / float(cc_s15(0.0, 0.011)),
                     "eff_LSST_%": eff.get(label, np.nan)})
    res = pd.DataFrame(rows)
    res["R×eff (rel.)"] = res["R_IcBL_implicada_Gpc3"] * res["eff_LSST_%"]
    ref = res["R×eff (rel.)"].dropna()
    if len(ref):
        res["conteo_LSST_rel_al_primero"] = res["R×eff (rel.)"] / ref.iloc[0]
    res.to_csv(os.path.join(a.out, "rate.csv"), index=False, float_format="%.4g")
    with open(os.path.join(a.out, "rate.md"), "w", encoding="utf-8") as f:
        f.write("# Tasa de Ic-BL implicada por BTS (anclada a Ia) y conteos relativos en LSST\n\n"
                f"Conteos BTS del catálogo: Ic-BL {n_icbl}, Ia (todas las subclases) {n_ia}. "
                f"Ia: M_r ~ N({a.ia_m}, {a.ia_sigma}), R_Ia = {a.ia_rate:.3g} /año/Mpc³; "
                f"V_sel,Ia = {v_ia:.4g} Mpc³. Tasa de Ic-BL en ELAsTiCC (CC_S15 × 0.011, z = 0): "
                f"{cc_s15(0.0, 0.011) * 1e9:.0f} Gpc⁻³ año⁻¹.\n\n")
        f.write(res.to_string(index=False, float_format=lambda x: f"{x:.3g}") + "\n")
    print(open(os.path.join(a.out, "rate.md"), encoding="utf-8").read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
