"""Eficiencia espectroscópica empírica de DES-SN5YR (tarea T1 del plan frolicking-ember, 2026-12-17).

Las simulaciones oficiales de DES-SN5YR no modelan la selección espectroscópica (SEARCHEFF_SPEC_FILE:
ZERO). Aquí se mide de los datos: de los 19706 transientes con fotometría SMP, qué fracción recibió un
tipo espectroscópico (SNTYPE ≠ 0), en función de la magnitud en el pico en r y de la profundidad del
campo (profundos C3 y X3; someros el resto). Se ajusta
    ε(m) = e0 / (1 + exp((m − m50) / width))
por máxima verosimilitud binomial, una curva por profundidad, y `select` la aplica a eventos simulados.

Supuesto (a verificar en T1-c): la eficiencia no depende del tipo. DES priorizó candidatas a Ia, así
que para CC podría ser menor a la misma magnitud; el control es el modo `all`, sin tipos.

Uso:
    python nmf/des_speceff.py --head .../DES-SN5YR_DES_HEAD.FITS.gz --phot .../DES-SN5YR_DES_PHOT.FITS.gz \
        --out catalog/des
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy import optimize

DEEP_FIELDS = ("C3", "X3")
PHOTFLAG_REJECT = 1016
ZP = 27.5


def _str(a):
    return np.char.strip(np.asarray(a).astype(str))


def peak_table(head_path, phot_path, reject_mask=PHOTFLAG_REJECT, extra=()):
    """DataFrame[snid, sntype, typed, m_r, m_i, field, deep, z, specz] (pico = máximo FLUXCAL), más
    las columnas `extra` del HEAD que existan (p. ej. SIM_TYPE_INDEX de una simulación SNANA)."""
    from astropy.io import fits
    h = fits.open(head_path)[1].data
    p = fits.open(phot_path)[1].data
    band, field = np.char.replace(_str(p["BAND"]), "DES-", ""), _str(p["FIELD"])   # sims: DES-r
    flux = np.asarray(p["FLUXCAL"], float)
    good = (band != "-") & ((np.asarray(p["PHOTFLAG"]) & reject_mask) == 0)
    snid = _str(h["SNID"])
    extra = [c for c in extra if c in h.columns.names]
    rows = []
    for k in range(len(h)):
        a, b = int(h["PTROBS_MIN"][k]) - 1, int(h["PTROBS_MAX"][k])
        ok, bb, ff = good[a:b], band[a:b], flux[a:b]
        mags = {}
        for x in ("r", "i"):
            m = ok & (bb == x)
            fmax = ff[m].max() if m.any() else -1.0
            mags[x] = ZP - 2.5 * np.log10(fmax) if fmax > 0 else np.nan
        fl = pd.Series(field[a:b][ok]).mode()
        fld = fl.iloc[0] if len(fl) else ""
        st = int(h["SNTYPE"][k])
        rows.append({"snid": snid[k], "sntype": st, "typed": st != 0, "m_r": mags["r"],
                     "m_i": mags["i"], "field": fld, "deep": fld in DEEP_FIELDS,
                     "z": float(h["REDSHIFT_HELIO"][k]), "specz": float(h["HOSTGAL_SPECZ"][k]),
                     **{c: h[c][k].item() if hasattr(h[c][k], "item") else h[c][k] for c in extra}})
    return pd.DataFrame(rows)


def _wilson(k, n, zc=1.0):
    """Intervalo de Wilson (1σ por defecto)."""
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + zc ** 2 / n
    c = (p + zc ** 2 / (2 * n)) / d
    h = zc * np.sqrt(p * (1 - p) / n + zc ** 2 / (4 * n ** 2)) / d
    return max(0.0, c - h), min(1.0, c + h)


def efficiency(t, col="m_r", bins=np.arange(18.0, 26.01, 0.5)):
    """DataFrame[deep, m_lo, m_hi, n, n_typed, eff, eff_lo, eff_hi] por bin y profundidad."""
    rows = []
    for deep, s in t.groupby("deep"):
        for lo, hi in zip(bins[:-1], bins[1:]):
            m = (s[col] > lo) & (s[col] <= hi)
            n, k = int(m.sum()), int(s.loc[m, "typed"].sum())
            lo_, hi_ = _wilson(k, n)
            rows.append({"deep": bool(deep), "m_lo": float(lo), "m_hi": float(hi), "n": n,
                         "n_typed": k, "eff": k / n if n else np.nan, "eff_lo": lo_, "eff_hi": hi_})
    return pd.DataFrame(rows)


def sigmoid(m, e0, m50, width):
    return e0 / (1.0 + np.exp((np.asarray(m, float) - m50) / width))


def fit_sigmoid(t, col="m_r"):
    """DataFrame[deep, e0, m50, width, n] por máxima verosimilitud binomial."""
    out = []
    for deep, s in t.groupby("deep"):
        s = s[np.isfinite(s[col])]
        m, y = s[col].to_numpy(), s["typed"].to_numpy(bool)

        def nll(q):
            e0, m50, lw = q
            p = np.clip(sigmoid(m, e0, m50, np.exp(lw)), 1e-12, 1 - 1e-12)
            return -(np.log(p[y]).sum() + np.log(1 - p[~y]).sum())

        r = optimize.minimize(nll, [0.5, 22.0, np.log(0.4)], method="L-BFGS-B",
                              bounds=[(1e-3, 1.0), (18.0, 26.0), (np.log(0.02), np.log(3.0))])
        out.append({"deep": bool(deep), "e0": r.x[0], "m50": r.x[1],
                    "width": float(np.exp(r.x[2])), "n": len(s)})
    return pd.DataFrame(out)


def select(mag, deep, params, rng):
    """Marca de selección espectroscópica de eventos simulados (mag en el pico en r, campo profundo)."""
    mag, deep = np.asarray(mag, float), np.asarray(deep, bool)
    p = np.zeros(mag.size)
    for d in (False, True):
        q = params[params["deep"] == d].iloc[0]
        p[deep == d] = sigmoid(mag[deep == d], q["e0"], q["m50"], q["width"])
    p = np.where(np.isfinite(p), p, 0.0)
    return rng.random(mag.size) < p


def _md(df):
    try:
        return df.to_markdown(index=False, floatfmt=".3f")
    except ImportError:                                    # sin tabulate
        return df.to_string(index=False, float_format=lambda x: f"{x:.3f}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--head", required=True)
    ap.add_argument("--phot", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    t = peak_table(a.head, a.phot)
    t.to_csv(os.path.join(a.out, "des_peaks.csv"), index=False)
    e = efficiency(t)
    e.to_csv(os.path.join(a.out, "des_speceff_bins.csv"), index=False)
    f = fit_sigmoid(t)
    f.to_csv(os.path.join(a.out, "des_speceff.csv"), index=False)
    with open(os.path.join(a.out, "des_speceff.md"), "w", encoding="utf-8") as fh:
        fh.write("# Eficiencia espectroscópica empírica de DES-SN5YR\n\n")
        fh.write(f"{len(t)} transientes con SMP; {int(t['typed'].sum())} con tipo espectroscópico "
                 "(SNTYPE ≠ 0). Pico = máximo FLUXCAL en r (PHOTFLAG & 1016 = 0). Profundos: "
                 f"{', '.join(DEEP_FIELDS)}.\n\n")
        fh.write("ε(m_r) = e0 / (1 + exp((m_r − m50)/width)), máxima verosimilitud binomial:\n\n")
        fh.write(_md(f))
        fh.write("\n\nPor bin (intervalo de Wilson 1σ):\n\n")
        fh.write(_md(e[e["n"] > 0]))
        fh.write("\n\nSupuesto: la eficiencia no depende del tipo de SN (DES priorizó Ia); se "
                 "contrasta con el modo `all` de des_compare.\n")
    print(f.to_string(index=False))


if __name__ == "__main__":
    main()
