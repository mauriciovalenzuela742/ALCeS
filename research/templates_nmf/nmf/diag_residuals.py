"""Residuos fuera de muestra del NMF por banda, fase y muestra (diagnóstico, 2026-11-25).

Por qué: en Ic-BL (pseudo-bolométrica, caso A) el χ²/punto de validación de los objetos con ≥3
bandas queda en ≈ 3 con cualquier k, con o sin pesos por grupo y con o sin corte en +90 d, mientras
los de ZTF (g, r) dan ≈ 0.9. Este script separa tres hipótesis:
1. color del host sin corregir: residuos de signo opuesto en el azul y en el rojo del mismo objeto;
2. errores subestimados o calibración de una muestra (p. ej. B de PTF en Vega): χ² alto en todas las
   fases de esa muestra o banda, con pull mediano ≈ 0 (dispersión) o ≠ 0 (sesgo);
3. una banda o fase que el template no representa.

Repite la validación de `photcv.phot_cv` (mismos pliegues, misma H por pliegue, misma mitad de ajuste
y de prueba) y guarda cada punto de prueba: pull = (y − modelo) / σ.

Uso (en Leftraru, con SLURM: ajusta el GP de cada objeto):
    python nmf/diag_residuals.py --classes icbl --case A --variant bol --k 5 --alpha 0.01 \
        --t-max 90 --out nmf/out/icbl_alt/diag
Escribe `residuals.csv` (un punto por fila) y `residuals.md` (tablas).
"""
import argparse
import os
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import photcv  # noqa: E402
import run_grid as R  # noqa: E402
import wnmf  # noqa: E402

PHASE_BINS = [-30, -10, 0, 10, 30, 60, 150]


def residuals_object(Hf, lnw_grid, t_grid, pts):
    """Como `photcv.score_object`, pero devuelve los puntos de prueba con su modelo."""
    A, ok = photcv.interp_components(Hf, lnw_grid, t_grid, pts["lnw"], pts["t"])
    fit = photcv.split_points(pts["t"], pts["band"])
    a, b = ok & fit, ok & ~fit
    if a.sum() < max(3, Hf.shape[0]) or b.sum() < 3:
        return None
    w = 1.0 / pts["err"] ** 2
    W = wnmf.transform(pts["y"][a][None, :], w[a][None, :], A[a].T)[0]
    model = A[b] @ W
    return pd.DataFrame({"band": pts["band"][b], "t": pts["t"][b], "lam": np.exp(pts["lnw"][b]),
                         "y": pts["y"][b], "model": model, "err": pts["err"][b],
                         "pull": (pts["y"][b] - model) / pts["err"][b]})


def build(args):
    grid = (np.arange(args.t_min, args.t_max + 1e-9, args.dt),
            np.geomspace(args.wave_min, args.wave_max, args.n_wave))
    t_grid, wave = grid
    ga = SimpleNamespace(dt=args.dt, dt_peak=0.5, radius=1.0, normalize="none")
    ph = R.load_class(args.cls, args.case, ["2005bf"])
    objs, table = R.process_objects(ph, R.load_distances(), grid, ga)
    sample = table.set_index("sn")["sample"]
    if args.variant in R.peakmod.STRETCH_VARIANTS:
        R.set_stretch(objs, rise=(args.variant == "bolstretch2"))
    imgs, sns, pts = [], [], []
    for o in objs:
        r = R.aligned(o, args.variant, grid, ga)
        if r is None or (r[1] > 0).sum() < R.MIN_CELLS:
            continue
        imgs.append((r[0].ravel(), r[1].ravel()))
        sns.append(o.sn)
        pts.append(r[2])
    V = np.array([m for m, _ in imgs])
    Wt = np.array([w for _, w in imgs])
    V = np.where(Wt > 0, V, 0.0)
    good = (Wt > 0).sum(0) >= R.MIN_OBJ
    V, Wt = V[:, good], Wt[:, good]
    alpha = args.alpha * float(np.median(Wt[Wt > 0]))
    groups = photcv.band_groups(pts)
    lnw_grid, shape = np.log(wave), (wave.size, t_grid.size)
    rows = []
    wanted = set(args.plot or [])
    for fold, test in enumerate(photcv.object_folds(V.shape[0], 5, 0)):
        train = np.setdiff1d(np.arange(V.shape[0]), test)
        _, H, _ = wnmf.fit(V[train], Wt[train], args.k, n_iter=300, alpha=alpha, seed=0)
        Hf = photcv.full_components(H, good, *shape)
        for i in test:
            if pts[i] is None:
                continue
            if sns[i] in wanted:
                # Con la H de su pliegue (el objeto no entró al ajuste de H).
                obj = next(o for o in objs if o.sn == sns[i])
                plot_object(Hf, lnw_grid, t_grid, pts[i], obj, table.set_index("sn").loc[sns[i]],
                            args.out)
            d = residuals_object(Hf, lnw_grid, t_grid, pts[i])
            if d is None:
                continue
            rows.append(d.assign(sn=sns[i], sample=sample.get(sns[i], ""), group=groups[i],
                                 fold=fold))
    missing = wanted - set(sns)
    if missing:
        print("sin imagen alineada (no entran al NMF):", sorted(missing))
    return pd.concat(rows, ignore_index=True)


def plot_object(Hf, lnw_grid, t_grid, pts, obj, row, out):
    """Fotometría alineada y ajuste del template (W con todos los puntos, H sin el objeto), por
    banda, en L_nu vs τ. Escribe `out/obj_<sn>.png` e imprime los datos de alineación."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    A, ok = photcv.interp_components(Hf, lnw_grid, t_grid, pts["lnw"], pts["t"])
    w = 1.0 / pts["err"] ** 2
    W = wnmf.transform(pts["y"][ok][None, :], w[ok][None, :], A[ok].T)[0]
    chi = float(np.mean(((pts["y"][ok] - A[ok] @ W) / pts["err"][ok]) ** 2))
    s_r = getattr(obj, "stretch_rise", getattr(obj, "stretch", 1.0))
    s_d = getattr(obj, "stretch", 1.0)
    info = (f"{obj.sn} ({row['sample']}): z = {row['z']:.4f}, μ = {row['mu']:.2f} "
            f"({row['dist_method']}); bandas {row['bands']}; {int(row['n_points'])} puntos "
            f"({int(row['n_spec_points'])} de espectros); t_max(bol) = {row['t_peak_bol']:.1f} d "
            f"± {row['t_peak_err_bol']:.1f}; t₋½ = {row['t_rise_half']:.1f} d, t₊½ = "
            f"{row['t_dec_half']:.1f} d; s_sub = {s_r:.2f}, s_caída = {s_d:.2f}; "
            f"l_t = {row['l_time']:.1f} d, l_λ = {row['l_wave']:.2f}; χ²/punto (todos, H fuera) "
            f"= {chi:.1f}; puntos fuera de la grilla: {int((~ok).sum())}")
    print(info, flush=True)
    bands = list(dict.fromkeys(pts["band"]))
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    tt = np.linspace(t_grid[0], t_grid[-1], 400)
    for c, b in enumerate(bands):
        m = pts["band"] == b
        col = f"C{c % 10}"
        ax.errorbar(pts["t"][m], pts["y"][m], pts["err"][m], fmt="o", ms=3, color=col,
                    label=f"{b} ({np.exp(pts['lnw'][m][0]):.0f} Å)")
        Ab, okb = photcv.interp_components(Hf, lnw_grid, t_grid,
                                           np.full(tt.size, pts["lnw"][m][0]), tt)
        mod = np.where(okb, Ab @ W, np.nan)
        ax.plot(tt, mod, "-", color=col, lw=1)
    ax.set_xlabel("τ = (t − t_max) / s  [d]")
    ax.set_ylabel("L_ν [1e27 erg/s/Hz]")
    ax.set_title(f"{obj.sn}: χ²/punto {chi:.1f}; s_sub {s_r:.2f}, s_caída {s_d:.2f}")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    os.makedirs(out, exist_ok=True)
    fig.savefig(os.path.join(out, f"obj_{obj.sn}.png"), dpi=110)
    plt.close(fig)


def _md(t):
    try:
        return t.to_markdown()
    except ImportError:   # sin tabulate
        return "```\n" + t.to_string() + "\n```"


def tables(d):
    d = d.assign(pull2=d["pull"] ** 2,
                 phase=pd.cut(d["t"], PHASE_BINS).astype(str))

    def agg(g):
        return g.agg(n=("pull", "size"), n_obj=("sn", "nunique"), chi2=("pull2", "mean"),
                     pull_med=("pull", "median"),
                     scatter=("pull", lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))))

    out = ["# Residuos fuera de muestra por banda, fase y muestra", "",
           "chi2 = media de pull²; pull_med ≠ 0 = sesgo; scatter = 1.48·MAD del pull "
           "(≈ 1 si los errores están bien).", ""]
    for title, keys in [("Por grupo", ["group"]), ("Por muestra", ["sample"]),
                        ("Por muestra y banda", ["sample", "band"]),
                        ("Multibanda por fase", ["group", "phase"])]:
        t = agg(d.groupby(keys))
        if keys == ["group", "phase"]:
            t = t.loc["multi"] if "multi" in t.index.get_level_values(0) else t
        out += [f"## {title}", "", _md(t.round(2)), ""]
    # Hipótesis de color: por objeto multibanda, pull mediano en el azul (< 5000 Å) y en el rojo
    # (> 6500 Å). Un color del host sin corregir da signos opuestos y correlación negativa.
    m = d[d["group"] == "multi"]
    po = m.groupby("sn").apply(lambda g: pd.Series({
        "blue": g.loc[g["lam"] < 5000, "pull"].median(),
        "red": g.loc[g["lam"] > 6500, "pull"].median(),
        "chi2": g["pull2"].mean(), "sample": g["sample"].iloc[0]}), include_groups=False)
    po = po.dropna(subset=["blue", "red"])
    if len(po) > 2:
        opp = float((np.sign(po["blue"]) != np.sign(po["red"])).mean())
        r = float(np.corrcoef(po["blue"].astype(float), po["red"].astype(float))[0, 1])
        out += ["## Color por objeto (multibanda)", "",
                f"{len(po)} objetos con puntos en el azul y en el rojo; signos opuestos en "
                f"{opp:.0%}; correlación azul-rojo {r:+.2f}.", "",
                _md(po.sort_values("chi2", ascending=False).round(2)), ""]
    return "\n".join(out)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--classes", dest="cls", default="icbl")
    ap.add_argument("--case", default="A")
    ap.add_argument("--variant", default="bol")
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--alpha", type=float, default=0.01)
    ap.add_argument("--t-min", type=float, default=-30.0)
    ap.add_argument("--t-max", type=float, default=90.0)
    ap.add_argument("--dt", type=float, default=3.0)
    ap.add_argument("--wave-min", type=float, default=R.WAVE_RANGE[0])
    ap.add_argument("--wave-max", type=float, default=R.WAVE_RANGE[1])
    ap.add_argument("--n-wave", type=int, default=R.N_WAVE)
    ap.add_argument("--out", default=os.path.join(HERE, "out", "diag"))
    ap.add_argument("--plot", nargs="*", default=[],
                    help="SN a graficar (datos alineados y ajuste con H sin el objeto)")
    args = ap.parse_args(argv)
    d = build(args)
    os.makedirs(args.out, exist_ok=True)
    d.to_csv(os.path.join(args.out, "residuals.csv"), index=False, float_format="%.6g")
    md = tables(d)
    with open(os.path.join(args.out, "residuals.md"), "w", encoding="utf-8") as f:
        f.write(md)
    print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
