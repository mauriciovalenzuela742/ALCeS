"""Recalibración gris de la fotometría sintética de espectros contra la fotometría del objeto.

Por qué (2026-11-14): en la grilla de SNII con la validación `photcv`, el caso A (espectros de
Gutiérrez+17 integrados con su flujo absoluto) dio un χ²/punto mediano por objeto de 22–53 contra
0.5–2.8 del caso B. La calibración absoluta de los espectros (pérdidas de rendija, estrellas
estándar, unidades arbitrarias en WISeREP) no coincide con la fotometría. Los espectros deben
aportar colores y forma en λ, no el nivel de flujo.

- `interp_phot`: flujo fotométrico de una banda en un instante, interpolado en log f entre el punto
  anterior y el siguiente si ambos están a ≤ `max_gap` días (o el promedio de los que estén a
  ≤ 0.5 d).
- `gray_scale`: escala de un espectro = mediana de f_fot / f_sint en las bandas ancla; devuelve
  también la dispersión (en ln) entre bandas, que se suma al error de los puntos.
- `recalibrate_table`: aplica lo anterior a una tabla de fotometría sintética (una fila por SN,
  noche y banda) y descarta los puntos sintéticos en bandas con fotometría a ≤ `gap_keep` días.
"""
import math

import numpy as np
import pandas as pd


def interp_phot(t_ph, f_ph, t, max_gap=3.0):
    t_ph, f_ph = np.asarray(t_ph, float), np.asarray(f_ph, float)
    ok = np.isfinite(t_ph) & np.isfinite(f_ph) & (f_ph > 0)
    t_ph, f_ph = t_ph[ok], f_ph[ok]
    if t_ph.size == 0:
        return math.nan
    near = np.abs(t_ph - t) <= 0.5
    if near.any():
        return float(np.exp(np.mean(np.log(f_ph[near]))))
    b, a = t_ph <= t, t_ph > t
    if not b.any() or not a.any():
        return math.nan
    i0 = np.flatnonzero(b)[np.argmax(t_ph[b])]
    i1 = np.flatnonzero(a)[np.argmin(t_ph[a])]
    if t - t_ph[i0] > max_gap or t_ph[i1] - t > max_gap:
        return math.nan
    x = (t - t_ph[i0]) / (t_ph[i1] - t_ph[i0])
    return float(np.exp((1 - x) * np.log(f_ph[i0]) + x * np.log(f_ph[i1])))


def gray_scale(syn, phot, t, max_gap=3.0):
    """`syn`: {banda: f_sint}; `phot`: {banda: (t, f)}. Devuelve (escala, dispersión ln, n)."""
    lr = []
    for b, fs in syn.items():
        if b not in phot or not (np.isfinite(fs) and fs > 0):
            continue
        fp = interp_phot(phot[b][0], phot[b][1], t, max_gap)
        if np.isfinite(fp) and fp > 0:
            lr.append(math.log(fp / fs))
    if not lr:
        return math.nan, math.nan, 0
    lr = np.array(lr)
    return float(np.exp(np.median(lr))), float(np.std(lr)) if lr.size > 1 else 0.0, lr.size


def recalibrate_table(syn, phot, max_gap=3.0, gap_keep=2.0, floor_mag=0.1,
                      keep_unanchored=False):
    """`syn`: DataFrame (sn, mjd, band, fnu_ujy, fnu_err_ujy, ...), un espectro = (sn, mjd).
    `phot`: DataFrame (sn, mjd, band, fnu_ujy). Devuelve la tabla recalibrada con columnas
    `scale`, `scale_scatter`, `n_anchor` y `recal` (False si no hubo ancla y se conservó).
    `keep_unanchored` conserva sin escalar solo los espectros de SN **sin ninguna fotometría**: en
    una SN con fotometría, un espectro sin ancla contradiría su nivel de flujo."""
    ph = {sn: {b: (gb["mjd"].to_numpy(float), gb["fnu_ujy"].to_numpy(float))
               for b, gb in g.groupby("band")}
          for sn, g in phot.groupby("sn")}
    out = []
    floor = floor_mag * math.log(10) / 2.5
    for (sn, t), g in syn.groupby(["sn", "mjd"], sort=False):
        p = ph.get(sn, {})
        scale, scat, n = gray_scale(dict(zip(g["band"], g["fnu_ujy"])), p, t, max_gap)
        g = g.copy()
        if n == 0:
            if not keep_unanchored or p:
                continue
            g["scale"], g["scale_scatter"], g["n_anchor"], g["recal"] = 1.0, math.nan, 0, False
            out.append(g)
            continue
        drop = [b in p and p[b][0].size and np.min(np.abs(p[b][0] - t)) <= gap_keep
                for b in g["band"]]
        g = g[~np.array(drop, bool)]
        if g.empty:
            continue
        g["fnu_ujy"] = g["fnu_ujy"] * scale
        g["fnu_err_ujy"] = g["fnu_ujy"] * math.hypot(floor, scat)
        g["scale"], g["scale_scatter"], g["n_anchor"], g["recal"] = scale, scat, n, True
        out.append(g)
    if not out:
        return syn.iloc[:0].assign(scale=[], scale_scatter=[], n_anchor=[], recal=[])
    return pd.concat(out, ignore_index=True)
