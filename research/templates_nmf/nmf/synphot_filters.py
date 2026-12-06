"""Fotometría sintética AB de SED de SNANA en filtros reales (A2, 2026-12-06).

Convención: la SED es f_λ en reposo a 10 pc (erg/s/cm²/Å). A redshift z, sin el factor de
distancia, f_obs(λ) = f(λ/(1+z)) / (1+z); la magnitud aparente es m = m_K(z) + μ(z), con m_K la que
devuelve `ab_mags`. Integración de conteo de fotones:
    m = −2.5 log10[ ∫ f_obs T λ dλ / (3631 Jy · c ∫ T/λ dλ) ].
"""
import numpy as np

C_AA = 2.99792458e18          # Å/s
F0_AB = 3631e-23              # erg/s/cm²/Hz


def read_filter(path):
    """(λ [Å], T) ordenado, con T ≥ 0."""
    d = np.loadtxt(path, comments="#")
    o = np.argsort(d[:, 0])
    return d[o, 0], np.clip(d[o, 1], 0.0, None)


def _interp_rows(x, Y, xn):
    """Interpolación lineal de cada fila de Y(x) en xn; 0 fuera del rango de x."""
    i = np.searchsorted(x, xn) - 1
    ok = (i >= 0) & (i < x.size - 1)
    i = np.clip(i, 0, x.size - 2)
    fr = (xn - x[i]) / (x[i + 1] - x[i])
    out = Y[..., i] * (1 - fr) + Y[..., i + 1] * fr
    return np.where(ok, out, 0.0)


def ab_mags(lam_sed, flam, lam_f, t_f, z=0.0):
    """Magnitud AB (sin el término de distancia) de cada fila de `flam` vista a redshift z.
    NaN si el flujo integrado no es positivo o si el filtro cae fuera de la SED."""
    flam = np.atleast_2d(flam)
    lr = lam_f / (1.0 + z)
    if lr[t_f > 0].min() < lam_sed[0] or lr[t_f > 0].max() > lam_sed[-1]:
        return np.full(flam.shape[0], np.nan)
    f = _interp_rows(lam_sed, flam, lr) / (1.0 + z)
    num = np.trapezoid(f * t_f * lam_f, lam_f, axis=-1)
    den = F0_AB * C_AA * np.trapezoid(t_f / lam_f, lam_f)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(num > 0, -2.5 * np.log10(num / den), np.nan)
