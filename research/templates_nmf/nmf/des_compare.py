"""Comparación de simulaciones SNANA de DES-SN5YR con los datos (tarea T1-c del plan frolicking-ember,
2026-12-17).

Mide simulación y datos con la misma función (`des_speceff.peak_table`: pico = máximo FLUXCAL en r,
campo más frecuente), así que no hay diferencias de definición entre los dos lados.

Modos:
- `spec`: los eventos detectados (los que SNANA escribe en *_HEAD.FITS) pasan por la eficiencia
  espectroscópica empírica (`catalog/des/des_speceff.csv`) y se comparan con las CC con tipo
  espectroscópico de DES en z, pico en r y fracciones por grupo (II, IIn, IIb, Ibc).
- `all` (control, sin tipos): detectados con z espectroscópico del huésped (HOSTGAL_SPECZ > 0) contra
  todos los transientes de DES con z espectroscópico del huésped. Requiere simular también Ia.

Uso:
    python nmf/des_compare.py --sim ~/DATASIM_DES/ALCES_DES5YR_v19_ibc ~/DATASIM_DES/ALCES_DES5YR_v19_ii \
        --label v19 --obs-peaks catalog/des/des_peaks.csv --speceff catalog/des/des_speceff.csv \
        --mode spec --out nmf/out/des_t1
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bts_sim as B  # noqa: E402
import des_speceff as S  # noqa: E402

# SNTYPE de V19 (simulación) y de DES-SN5YR (datos; +100 = tipo con "?")
GROUPS = {25: "II", 29: "II", 129: "II", 21: "IIn", 141: "IIn", 23: "IIb",
          32: "Ibc", 33: "Ibc", 35: "Ibc", 39: "Ibc", 139: "Ibc"}
UNCERTAIN = {129, 139, 141}
SIM_EXTRA = ("SIM_TYPE_INDEX", "SIM_TYPE_NAME", "SIM_TEMPLATE_INDEX", "SIM_REDSHIFT_HELIO",
             "SIM_PEAKMAG_r")
# SIM_TYPE_NAME de SNANA (tipo de NON1A.LIST); SNTYPE de las sims vale 100 + GENTYPE para todas
NAME_GROUPS = {"II": "II", "IIP": "II", "IIL": "II", "IIn": "IIn", "IIb": "IIb", "Ib": "Ibc",
               "Ic": "Ibc", "Ic-BL": "Ibc", "Ibc": "Ibc"}


def type_group(codes, strict=False):
    return np.array([None if (strict and int(c) in UNCERTAIN) else GROUPS.get(int(c))
                     for c in codes], dtype=object)


def name_group(names):
    return np.array([NAME_GROUPS.get((n.decode() if isinstance(n, bytes) else str(n)).strip())
                     for n in names], dtype=object)


def spec_selection(sim, params, rng):
    """Detectado y con tipo espectroscópico según la eficiencia empírica."""
    return sim["detected"].to_numpy(bool) & S.select(sim["m_r"], sim["deep"], params, rng)


def fraction_test(obs_groups, sim_groups):
    """χ² de las cuentas observadas por grupo contra las fracciones simuladas."""
    o = pd.Series(obs_groups).dropna().value_counts()
    f = pd.Series(sim_groups).dropna().value_counts(normalize=True)
    keys = sorted(set(o.index) | set(f.index))
    n_o = o.reindex(keys, fill_value=0)
    exp = f.reindex(keys, fill_value=0) * n_o.sum()
    ok = exp > 0
    if (~ok & (n_o > 0)).any():                           # grupo observado que la sim no produce
        p = 0.0
    else:
        p = float(stats.chisquare(n_o[ok], exp[ok]).pvalue) if ok.sum() > 1 else 1.0
    return {"p": p, "n_obs": n_o.to_dict(), "frac_sim": f.reindex(keys, fill_value=0).to_dict()}


def load_sim(dirs):
    """Eventos detectados de una o más GENVERSION de SNANA (formato FITS)."""
    out = []
    for d in dirs:
        for h in sorted(glob.glob(os.path.join(os.path.expanduser(d), "*_HEAD.FITS*"))):
            t = S.peak_table(h, h.replace("_HEAD.FITS", "_PHOT.FITS"), extra=SIM_EXTRA)
            t["genversion"] = os.path.basename(os.path.normpath(d))
            out.append(t)
    t = pd.concat(out, ignore_index=True)
    t["detected"] = True
    return t


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", nargs="+", required=True, help="directorios GENVERSION de SNANA")
    ap.add_argument("--label", required=True)
    ap.add_argument("--obs-peaks", required=True, help="catalog/des/des_peaks.csv")
    ap.add_argument("--speceff", required=True, help="catalog/des/des_speceff.csv")
    ap.add_argument("--mode", choices=["spec", "all"], default="spec")
    ap.add_argument("--strict", action="store_true", help="excluye los tipos con '?'")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    sim = load_sim(a.sim)
    obs = pd.read_csv(a.obs_peaks)
    params = pd.read_csv(a.speceff)
    if a.mode == "spec":
        sim = sim[spec_selection(sim, params, rng)].copy()
        sim["group"] = (name_group(sim["SIM_TYPE_NAME"]) if "SIM_TYPE_NAME" in sim
                        else type_group(sim["sntype"]))
        obs["group"] = type_group(obs["sntype"], strict=a.strict)
        obs = obs[obs["group"].notna() & (obs["specz"] > 0)]
        sim = sim[sim["group"].notna()]
    else:
        sim = sim[sim["specz"] > 0]
        obs = obs[obs["specz"] > 0]
    sim.to_csv(os.path.join(a.out, f"sim_{a.label}_{a.mode}.csv"), index=False)
    obs.to_csv(os.path.join(a.out, f"obs_{a.mode}.csv"), index=False)
    rows = [dict(B.compare(sim, obs, v), sample="all") for v in ("z", "m_r")]
    if a.mode == "spec":
        for g in ("II", "Ibc"):
            rows += [dict(B.compare(sim[sim["group"] == g], obs[obs["group"] == g], v), sample=g)
                     for v in ("z", "m_r")]
        ft = fraction_test(obs["group"], sim["group"])
    res = pd.DataFrame([r for r in rows if len(r) > 1])
    res.insert(0, "label", a.label)
    res.to_csv(os.path.join(a.out, f"des_compare_{a.label}_{a.mode}.csv"), index=False)
    with open(os.path.join(a.out, f"des_compare_{a.label}_{a.mode}.md"), "w", encoding="utf-8") as f:
        f.write(f"# DES-SN5YR: {a.label}, modo {a.mode}\n\n")
        f.write(f"{len(sim)} eventos simulados seleccionados; {len(obs)} observados.\n\n")
        f.write(S._md(res))
        if a.mode == "spec":
            f.write(f"\n\nFracciones por grupo: p(χ²) = {ft['p']:.3g}; observado {ft['n_obs']}; "
                    f"simulado {({k: round(v, 3) for k, v in ft['frac_sim'].items()})}\n")
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
