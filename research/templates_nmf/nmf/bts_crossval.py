"""Validación cruzada de la función de luminosidad contra BTS (2026-12-06, revisión ronda 1, C1).

Por qué: con pesos 1/V_max calculados con el mismo límite de 18.5 mag y una biblioteca en la que la
mayoría de las SED son de SN de BTS, que la simulación reproduzca BTS es casi una identidad. Aquí las
Ic-BL de BTS observadas se parten al azar en dos mitades; para predecir una mitad, las SED de esa
misma mitad salen de la biblioteca (peso 0) y se compara la simulación solo con esa mitad. Se repite
con varias semillas. La base H sigue aprendida con todos los objetos (límite declarado).

Uso:
    python nmf/bts_crossval.py --lib <SED_DIR> <INCLUDE> vmax --objects objects.csv \
        --seeds 10 --out nmf/out/bts_crossval_r8
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bts_sim as B  # noqa: E402
import synphot_filters as SP  # noqa: E402


def halves(names, seed):
    """Dos mitades disjuntas (listas) de los nombres, al azar con la semilla."""
    names = np.array(sorted(set(names)))
    rng = np.random.default_rng(seed)
    perm = rng.permutation(names.size)
    h = names.size // 2
    return list(names[perm[:h]]), list(names[perm[h:]])


def run(lib, tabs, base_w, obs, seeds, n, mw):
    rows = []
    for s in range(seeds):
        a, b = halves(obs["sn"], s)
        for part, test in enumerate((a, b)):
            w = np.where(lib["name"].isin(set(test)), 0.0, base_w)
            sim = B.simulate(lib, tabs, w, n, np.random.default_rng(1000 * s + part), mw)
            sel = sim[sim["sel"]]
            o = obs[obs["sn"].isin(set(test))]
            for var in ("z", "M_r", "g_r"):
                c = B.compare(sel, o, var)
                if c:
                    rows.append({"seed": s, "half": part, "n_sed_used": int((w > 0).sum()),
                                 "n_sed_removed": int(((w == 0) & (base_w > 0)).sum()), **c})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--lib", nargs=3, required=True, metavar=("SED_DIR", "INCLUDE", "PESOS"))
    ap.add_argument("--objects", default=None)
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--n", type=int, default=1000000)
    ap.add_argument("--cadence", type=float, default=3.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    filters = {b: SP.read_filter(os.path.join(B.FILTER_DIR, f"ztf-{b}.txt")) for b in "gr"}
    bts = pd.read_csv(B.BTS, dtype=str)
    bts_names = set(bts.loc[bts["subclass"] == "Ic-BL", "sn_name"])
    obs = B.observed(pd.read_csv(B.SAMPLE, dtype={"sn": str}), pd.read_csv(B.PHOT, dtype={"sn": str}),
                     bts_names)
    mw = obs[["a_g", "a_r"]].dropna().to_numpy()
    lib, tabs = B.load_library(a.lib[0], a.lib[1], filters, cadence=a.cadence)
    objects = pd.read_csv(a.objects, dtype={"sn": str}) if a.objects else None
    base_w = B.library_weights(lib, a.lib[2], objects, bts_names)
    res = run(lib, tabs, base_w, obs, a.seeds, a.n, mw)
    res.to_csv(os.path.join(a.out, "crossval.csv"), index=False, float_format="%.4g")
    summ = res.groupby("var").agg(n_tests=("KS_p", "size"), KS_p_median=("KS_p", "median"),
                                  frac_KS_p_lt_005=("KS_p", lambda p: float((p < 0.05).mean())),
                                  AD_p_median=("AD_p", "median"),
                                  med_sim_median=("med_sim", "median"))
    summ["med_obs_all"] = [float(np.nanmedian(obs[v])) for v in summ.index]
    with open(os.path.join(a.out, "crossval.md"), "w", encoding="utf-8") as f:
        f.write(f"# Validación cruzada de la LF contra BTS ({a.lib[2]}, {a.seeds} semillas × 2 "
                f"mitades, cadencia {a.cadence} d)\n\nCada mitad observada se predice sin sus "
                f"propias SED. Observadas: {len(obs)}.\n\n")
        f.write(summ.to_string(float_format=lambda x: f"{x:.3g}") + "\n")
    print(open(os.path.join(a.out, "crossval.md"), encoding="utf-8").read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
