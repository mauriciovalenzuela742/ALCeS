"""Distancias y luminosidades para los templates NMF.

Uso:
    python distances.py [--out out/distances.csv]

Decisión del profesor (2026-11-12): flujo de Hubble con z_CMB >= Z_HF; por debajo, solo
distancias independientes (Cefeidas, TRGB, SBF, Tully-Fisher...). Sin distancia, el objeto queda
fuera del NMF (`dist_status`). No se corrige por extinción del host.

Las distancias independientes salen de las filas `dist_method=independent` de
`catalog/objects/parts/*.csv` (las escribe el agente 1; ver `agents/template-scout.md`). Si hay
varias para una SN, se usa la de menor `dist_mod_err`. Las coordenadas para pasar a z_CMB salen de
`sample.csv` o, si no están, de cualquier fuente del catálogo con ra/dec.

Escribe `out/distances.csv` (una fila por SN de las muestras armadas) y
`out/lowz_targets.csv` (las SN con z < Z_HF que aún no tienen distancia independiente: es la lista
de trabajo del agente).
"""
import argparse
import glob
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CATALOG = os.path.join(HERE, "..", "catalog")
sys.path.insert(0, CATALOG)
from viability import Z_HF, norm_name  # noqa: E402

C_KMS = 299792.458
# Cosmología de las simulaciones de ALCeS (plana).
H0, OM = 70.0, 0.315
V_PEC = 300.0  # km/s, dispersión de velocidades peculiares para el error de mu en flujo de Hubble
# Dipolo del CMB (Planck 2018): 369.82 km/s hacia (l, b) = (264.021, 48.253), en ecuatoriales J2000.
V_CMB = 369.82
APEX_RA, APEX_DEC = 167.942, -6.944
PC_CM = 3.0856775814913673e18
UJY = 1e-29  # erg/s/cm2/Hz

SAMPLES = {
    "csp_snii": os.path.join(HERE, "out", "csp_snii", "sample.csv"),
    "csp_sesn": os.path.join(HERE, "out", "csp_sesn", "sample.csv"),
    "cfa_sesn": os.path.join(HERE, "out", "cfa_sesn", "sample.csv"),
    "ztf_icbl": os.path.join(HERE, "out", "ztf_icbl", "sample.csv"),
    "ptf_icbl": os.path.join(HERE, "out", "ptf_icbl", "sample.csv"),
    "osc_icbl": os.path.join(HERE, "out", "osc_icbl", "sample.csv"),
}


def z_cmb(z_helio, ra, dec):
    """Redshift en el sistema del CMB: (1 + z_hel) = (1 + z_cmb)(1 - v_sol·n/c)."""
    ra, dec = np.radians(ra), np.radians(dec)
    a_ra, a_dec = math.radians(APEX_RA), math.radians(APEX_DEC)
    cos_t = (np.sin(dec) * math.sin(a_dec)
             + np.cos(dec) * math.cos(a_dec) * np.cos(ra - a_ra))
    return (1.0 + np.asarray(z_helio)) / (1.0 - V_CMB * cos_t / C_KMS) - 1.0


def dl_mpc(z, h0=H0, om=OM):
    """Distancia de luminosidad en Mpc, ΛCDM plano (integración numérica)."""
    z = np.atleast_1d(np.asarray(z, dtype=float))
    out = np.empty_like(z)
    for i, zi in enumerate(z):
        x = np.linspace(0.0, zi, 2001)
        e = np.sqrt(om * (1 + x) ** 3 + (1 - om))
        out[i] = (1 + zi) * C_KMS / h0 * np.trapezoid(1.0 / e, x)
    return out


def mu_from_dl(dl):
    return 5.0 * np.log10(np.asarray(dl) * 1e6 / 10.0)


def mu_err_pec(z, v=V_PEC):
    """Error de mu por velocidad peculiar (aproximación de bajo z)."""
    return 5.0 / math.log(10) * v / (C_KMS * np.asarray(z))


def lnu_factor(mu, z):
    """Factor que pasa f_nu observado [µJy] a L_nu en reposo [erg/s/Hz]:
    L_nu(λ/(1+z)) = 4π d_L² f_nu(λ) / (1+z)."""
    d_cm = 10.0 ** (np.asarray(mu) / 5.0 + 1.0) * PC_CM
    return 4.0 * math.pi * d_cm ** 2 * UJY / (1.0 + np.asarray(z))


def load_catalog_parts(parts_dir):
    frames = []
    for f in sorted(glob.glob(os.path.join(parts_dir, "*.csv"))):
        d = pd.read_csv(f, dtype=str, keep_default_na=False)
        for c in ("alt_names", "ra", "dec", "dist_mod", "dist_mod_err", "dist_method", "dist_ref"):
            if c not in d.columns:
                d[c] = ""
        frames.append(d)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _keys(row):
    return [norm_name(n) for n in [row["sn_name"]] + row["alt_names"].split(";") if n.strip()]


def independent_table(parts):
    """{nombre normalizado: (mu, mu_err, ref, source_id)} con la mejor distancia independiente."""
    best = {}
    ind = parts[parts["dist_method"] == "independent"]
    for _, r in ind.iterrows():
        try:
            mu = float(r["dist_mod"])
        except ValueError:
            continue
        try:
            err = float(r["dist_mod_err"])
        except ValueError:
            err = math.nan
        ref = r["dist_ref"] or r["source_id"]
        for k in _keys(r):
            old = best.get(k)
            # Gana la que tiene error; entre dos con error, la de menor error.
            if old is None or (math.isnan(old[1]) and not math.isnan(err)) or err < old[1]:
                best[k] = (mu, err, ref, r["source_id"])
    return best


def coord_table(parts):
    out = {}
    for _, r in parts.iterrows():
        try:
            ra, dec = float(r["ra"]), float(r["dec"])
        except ValueError:
            continue
        for k in _keys(r):
            out.setdefault(k, (ra, dec))
    return out


def assign(samples, parts, z_hf=Z_HF):
    """Una fila por (muestra, SN) con z_CMB, mu, su error y de dónde salió."""
    indep, coords = independent_table(parts), coord_table(parts)
    rows = []
    for name, smp in samples.items():
        for _, s in smp.iterrows():
            key = norm_name(s["sn"])
            ra, dec = s.get("ra", math.nan), s.get("dec", math.nan)
            if not (np.isfinite(ra) and np.isfinite(dec)) and key in coords:
                ra, dec = coords[key]
            zh = float(s["z_helio"])
            has_pos = bool(np.isfinite(ra) and np.isfinite(dec))
            zc = float(z_cmb(zh, ra, dec)) if has_pos else zh
            row = {"sample": name, "sn": s["sn"], "ra": ra, "dec": dec, "z_helio": zh, "z_cmb": zc,
                   "z_cmb_from_pos": has_pos, "mu": math.nan, "mu_err": math.nan,
                   "dist_method": "", "dist_ref": "", "dist_status": ""}
            if key in indep:
                mu, err, ref, src = indep[key]
                row.update(mu=mu, mu_err=err, dist_method="independent", dist_ref=f"{ref} ({src})",
                           dist_status="ok")
            elif zc >= z_hf:
                row.update(mu=float(mu_from_dl(dl_mpc(zc))[0]), mu_err=float(mu_err_pec(zc)),
                           dist_method="hubble_flow", dist_ref=f"H0={H0:g}, Om={OM:g}",
                           dist_status="ok")
            else:
                row["dist_status"] = "falta_independiente"
            rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default=os.path.join(CATALOG, "objects", "parts"))
    ap.add_argument("--out", default=os.path.join(HERE, "out", "distances.csv"))
    args = ap.parse_args(argv)

    samples = {k: pd.read_csv(p, dtype={"sn": str}) for k, p in SAMPLES.items() if os.path.exists(p)}
    d = assign(samples, load_catalog_parts(args.parts))
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    d.to_csv(args.out, index=False, float_format="%.6g")
    todo = d[d["dist_status"] == "falta_independiente"][["sample", "sn", "ra", "dec", "z_helio", "z_cmb"]]
    todo.to_csv(os.path.join(os.path.dirname(args.out), "lowz_targets.csv"), index=False,
                float_format="%.6g")
    print(d.groupby(["sample", "dist_method"], dropna=False).size().to_string())
    print(f"sin distancia (z_CMB < {Z_HF}): {len(todo)} -> lowz_targets.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
