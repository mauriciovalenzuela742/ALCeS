"""Tabla comparativa de la grilla de `run_grid.py`.

Uso:
    python compare_grid.py [--out out/grid]

Lee `out/grid/<clase>/<variante>_<caso>/summary.json` y escribe `out/grid/<clase>/grid.md`
con el número de objetos, la cobertura, el χ² de la validación cruzada del k elegido, k, alpha y el
χ² reducido del ajuste, además de los objetos que cada alineación descartó y por qué.
"""
import argparse
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def _fmt(x):
    return "—" if x is None else f"{x:.2f}"


def table(cls_dir):
    rows = []
    for f in sorted(glob.glob(os.path.join(cls_dir, "*_*", "summary.json"))):
        name = os.path.basename(os.path.dirname(f))
        variant, case = name.rsplit("_", 1)
        with open(f, encoding="utf-8") as fh:
            s = json.load(fh)
        cv = {(c["a"], c["k"]): c for c in s.get("cv", [])}
        best = cv.get((s.get("a"), s.get("k")), {})
        drop = ", ".join(f"{k}: {v}" for k, v in s.get("dropped", {}).items()) or "—"
        rows.append(
            f"| {variant} | {case} | {s.get('n_obj', 0)} | {s.get('n_pix', '—')} | "
            f"{s.get('coverage', 0):.0%} | {s.get('k', '—')} | {s.get('a', '—')} | "
            f"{best.get('mean', float('nan')):.2f} ± {best.get('std', float('nan')):.2f} | "
            f"{s.get('chi2_red', float('nan')):.2f} | {s.get('cv_kind', 'cells')} | "
            f"{_fmt(s.get('chi2_obj_median'))} | {drop} |")
    head = ["| alineación | caso | objetos | píxeles | cobertura | k | alpha | "
            "χ² CV (k elegido) | χ² reducido | CV | χ²/punto por objeto (mediana) | "
            "descartados |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    return head + rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "out", "grid"))
    args = ap.parse_args(argv)
    for cls_dir in sorted(glob.glob(os.path.join(args.out, "*"))):
        if not os.path.isdir(cls_dir):
            continue
        cls = os.path.basename(cls_dir)
        lines = [f"# Grilla NMF ln λ × t: {cls}", "",
                 "Caso A: fotometría + fotometría sintética de espectros. Caso B: solo fotometría.",
                 "CV `phot` (desde 2026-11-14): χ² por punto fotométrico de prueba, con objetos "
                 "fuera para H y la mitad de los puntos para W; ≈ 1 es un buen ajuste y se compara "
                 "entre configuraciones. CV `cells`: celdas ocultas de la imagen GP (solo "
                 "comparable con los mismos objetos y píxeles).", ""] + table(cls_dir)
        md = "\n".join(lines) + "\n"
        with open(os.path.join(cls_dir, "grid.md"), "w", encoding="utf-8") as f:
            f.write(md)
        print(md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
