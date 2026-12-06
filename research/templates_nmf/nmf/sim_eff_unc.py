"""Incertidumbre de la eficiencia de detección de las simulaciones de SNANA (A4, 2026-12-06).

Dos fuentes de error:
1. Monte Carlo: intervalo de Wilson del cociente detectadas / generadas.
2. Biblioteca de SED: la eficiencia depende de qué SN tocaron en la muestra de templates. Se
   remuestrean las SED (NON1A_INDEX) con reemplazo; cada SED pesa lo que generó en la simulación
   (eso ya refleja WGT o 1/Vmax) y aporta su propia eficiencia. Con 6 SED (V19) este error domina.

La diferencia contra un modelo de referencia se reporta con bootstraps independientes.

Uso:
    python nmf/sim_eff_unc.py --dump V19.DUMP NMF.DUMP --label V19 NMF --ref V19 \
        --out paper/icbl_nmf/results/eff/wfd.md
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_snana_sim import read_dump  # noqa: E402

Z95 = 1.959963984540054


def wilson(k, n, z=Z95):
    """Intervalo de Wilson para k éxitos en n intentos."""
    if n == 0:
        return np.nan, np.nan
    p = k / n
    den = 1 + z ** 2 / n
    c = (p + z ** 2 / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return c - h, c + h


def detected(d):
    """Bit 1 de SIM_SEARCHEFF_MASK: pasa el trigger (igual que compare_snana_sim)."""
    if "SIM_SEARCHEFF_MASK" not in d:
        return np.ones(len(d), bool)
    return (d["SIM_SEARCHEFF_MASK"].fillna(0).astype(int).to_numpy() & 1) > 0


def per_sed(d):
    """Tabla por SED: eventos generados y detectados."""
    t = pd.DataFrame({"sed": d["NON1A_INDEX"].to_numpy(), "det": detected(d)})
    return t.groupby("sed")["det"].agg(n="size", k="sum").reset_index()


def sed_bootstrap(tab, n_boot=5000, seed=0, w=None):
    """Eficiencias bootstrap: SED remuestreadas con reemplazo. Sin `w`, cada SED pesa lo que generó
    (eficiencia = Σk/Σn); con `w` (peso de biblioteca por fila de `tab`), eficiencia = Σ w e / Σ w
    con e = k/n de cada SED: la reponderación exacta de la simulación a otros pesos de biblioteca."""
    rng = np.random.default_rng(seed)
    n, k = tab["n"].to_numpy(float), tab["k"].to_numpy(float)
    idx = rng.integers(0, len(tab), size=(n_boot, len(tab)))
    if w is None:
        return k[idx].sum(axis=1) / n[idx].sum(axis=1)
    w = np.asarray(w, float)
    e = k / n
    return (w[idx] * e[idx]).sum(axis=1) / w[idx].sum(axis=1)


def read_weights(path, tab):
    """Pesos por SED (CSV index,weight) alineados con `tab`; SED sin peso -> 0."""
    if path in (None, "", "-"):
        return None
    w = pd.read_csv(path).set_index("index")["weight"]
    return tab["sed"].map(w).fillna(0.0).to_numpy(float)


def summarize(dumps, labels, ref=None, n_boot=5000, seed=0, weights=None):
    rows, boots = [], {}
    weights = weights or [None] * len(dumps)
    for path, lab, wpath in zip(dumps, labels, weights):
        d = read_dump(path)
        tab = per_sed(d)
        w = read_weights(wpath, tab)
        n, k = int(tab["n"].sum()), int(tab["k"].sum())
        lo, hi = wilson(k, n)
        if w is not None:                     # reponderada: Wilson no aplica; error binomial
            e = tab["k"].to_numpy(float) / tab["n"].to_numpy(float)
            eff = float((w * e).sum() / w.sum())
            se = float(np.sqrt((w ** 2 * e * (1 - e) / tab["n"].to_numpy(float)).sum()) / w.sum())
            lo, hi = eff - 1.96 * se, eff + 1.96 * se
            k = eff * n                       # para que eficiencia_% sea la reponderada
            tab = tab.assign(k=e * w / w.sum() * n)   # contribución a las detecciones
        b = sed_bootstrap(per_sed(d), n_boot, seed, w)
        boots[lab] = b
        # cuánto depende el total de pocas SN
        top = tab.assign(share=tab["k"] / max(k, 1)).sort_values("share", ascending=False)
        rows.append({"modelo": lab, "n_sed": len(tab), "n_gen": n, "n_det": k,
                     "eficiencia_%": 100 * k / n,
                     "wilson95_%": f"{100 * lo:.2f}–{100 * hi:.2f}",
                     "sed_boot_sd_%": 100 * b.std(),
                     "sed_boot95_%": f"{100 * np.percentile(b, 2.5):.2f}–"
                                     f"{100 * np.percentile(b, 97.5):.2f}",
                     "max_frac_det_1_sed": float(top["share"].iloc[0]),
                     "n_sed_50%_det": int(np.searchsorted(top["share"].cumsum().to_numpy(), 0.5) + 1)})
    res = pd.DataFrame(rows)
    diffs = []
    if ref is not None and ref in boots:
        e = res.set_index("modelo")["eficiencia_%"]
        for lab in labels:
            if lab == ref:
                continue
            dd = 100 * (boots[lab] - boots[ref])
            diffs.append({"modelo": lab, "ref": ref, "dif_%": e[lab] - e[ref],
                          "boot95_%": f"{np.percentile(dd, 2.5):.2f} a {np.percentile(dd, 97.5):.2f}",
                          "P(dif>0)": float((dd > 0).mean())})
    return res, pd.DataFrame(diffs)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", nargs="+", required=True)
    ap.add_argument("--label", nargs="+", required=True)
    ap.add_argument("--ref", default=None)
    ap.add_argument("--sed-weights", nargs="+", default=None,
                    help="un CSV index,weight por --dump ('-' = pesos de la simulación)")
    ap.add_argument("--n-boot", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--title", default="")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if len(a.dump) != len(a.label):
        sys.exit("--dump y --label deben tener el mismo largo")
    if a.sed_weights and len(a.sed_weights) != len(a.dump):
        sys.exit("--sed-weights debe tener un valor por --dump")
    res, diffs = summarize(a.dump, a.label, a.ref, a.n_boot, a.seed, a.sed_weights)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as f:
        f.write(f"# Eficiencia con incertidumbre {a.title}\n\n")
        f.write(res.to_string(index=False) + "\n\n")
        if len(diffs):
            f.write(f"## Diferencia contra {a.ref} (bootstrap de SED independiente)\n\n")
            f.write(diffs.to_string(index=False) + "\n")
    print(open(a.out, encoding="utf-8").read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
