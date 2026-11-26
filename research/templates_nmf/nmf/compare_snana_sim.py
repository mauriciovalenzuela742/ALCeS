"""Compara dos simulaciones de SNANA a partir de sus .DUMP (validación del template, 2026-11-26).

Uso:
    python nmf/compare_snana_sim.py --dump A.DUMP B.DUMP --label NMF V19 --out nmf/out/snana/simtest
Escribe `compare.md` (eficiencia, redshift, magnitud absoluta efectiva PEAKMAG − MU y color en el
máximo, de todas las generadas y de las que pasan el trigger) y `compare.png`.
Las magnitudes de SNANA incluyen la corrección K y la extinción de la Vía Láctea; PEAKMAG − MU es
una magnitud absoluta "efectiva" en la banda observada, útil para comparar modelos a igual z.
"""
import argparse
import os

import numpy as np
import pandas as pd


def read_dump(path):
    cols, rows = None, []
    with open(path) as f:
        for ln in f:
            p = ln.split()
            if not p:
                continue
            if p[0] == "VARNAMES:":
                cols = p[1:]
            elif p[0] == "SN:" and cols:
                rows.append(p[1:])
    d = pd.DataFrame(rows, columns=cols)
    return d.apply(pd.to_numeric, errors="coerce")


def summarize(d, label, zbins):
    # Bit 1 de SIM_SEARCHEFF_MASK: pasa el trigger del pipeline (APPLY_SEARCHEFF_OPT = 1).
    acc = ((d["SIM_SEARCHEFF_MASK"].fillna(0).astype(int) & 1) > 0
           if "SIM_SEARCHEFF_MASK" in d else pd.Series(True, index=d.index))
    out = {"modelo": label, "n_gen": len(d), "eficiencia": float(acc.mean())}
    lowz = d["ZCMB"] < 0.1
    for b in ("g", "r", "i"):
        c = f"PEAKMAG_{b}"
        if c in d:
            m = d[c] - d["MU"]
            ok = lowz & (d[c] < 90)
            out[f"M_{b} (z<0.1) mediana"] = float(np.median(m[ok])) if ok.any() else np.nan
            out[f"M_{b} (z<0.1) 16–84"] = (f"{np.percentile(m[ok], 16):.2f} – "
                                           f"{np.percentile(m[ok], 84):.2f}") if ok.any() else ""
    if {"PEAKMAG_g", "PEAKMAG_r"} <= set(d):
        ok = lowz & (d["PEAKMAG_g"] < 90) & (d["PEAKMAG_r"] < 90)
        out["g−r (z<0.1) mediana"] = float(np.median((d["PEAKMAG_g"] - d["PEAKMAG_r"])[ok]))
    out["z mediana (trigger)"] = float(np.median(d.loc[acc, "ZCMB"])) if acc.any() else np.nan
    out["z 90% (trigger)"] = float(np.percentile(d.loc[acc, "ZCMB"], 90)) if acc.any() else np.nan
    h, _ = np.histogram(d.loc[acc, "ZCMB"], zbins)
    return out, h, acc


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", nargs="+", required=True)
    ap.add_argument("--label", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    zbins = np.linspace(0, 1.5, 31)
    rows, ds = [], []
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for path, lab in zip(args.dump, args.label):
        d = read_dump(path)
        s, h, acc = summarize(d, lab, zbins)
        rows.append(s)
        ds.append((lab, d, acc))
        ax[0].step(zbins[1:], h / max(h.sum(), 1), label=lab)
        lowz = (d["ZCMB"] < 0.1) & (d["PEAKMAG_r"] < 90)
        ax[1].hist((d["PEAKMAG_r"] - d["MU"])[lowz], bins=np.arange(-22, -13, 0.25),
                   histtype="step", density=True, label=lab)
        ok = lowz & (d["PEAKMAG_g"] < 90)
        ax[2].hist((d["PEAKMAG_g"] - d["PEAKMAG_r"])[ok], bins=np.arange(-1, 2, 0.05),
                   histtype="step", density=True, label=lab)
    ax[0].set_xlabel("z (pasan el trigger)")
    ax[1].set_xlabel("PEAKMAG_r − MU (z < 0.1)")
    ax[2].set_xlabel("g − r en el máximo (z < 0.1)")
    for a in ax:
        a.legend(fontsize=8)
    fig.tight_layout()
    os.makedirs(args.out, exist_ok=True)
    fig.savefig(os.path.join(args.out, "compare.png"), dpi=110)
    t = pd.DataFrame(rows).set_index("modelo").T
    try:
        md = t.to_markdown()
    except ImportError:
        md = "```\n" + t.to_string() + "\n```"
    with open(os.path.join(args.out, "compare.md"), "w", encoding="utf-8") as f:
        f.write("# Comparación de simulaciones SNANA\n\n" + md + "\n")
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
