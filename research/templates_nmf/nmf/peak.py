"""Alineación temporal por la luminosidad máxima (decisión del profesor del 2026-11-12).

Reemplaza la alineación por el fin del plateau. Se prueban tres definiciones del máximo sobre la
imagen GP fina (L_nu en ln λ × t, en reposo):

- `bol`:       máximo de la luminosidad pseudo-bolométrica, ∫ L_nu dnu sobre el rango de λ que
               cubren los datos del objeto (dnu = nu dlnλ).
- `band`:      máximo de la fila de λ más cercana a REF_WAVE (5500 Å, tipo V en reposo).
- `perlambda`: cada fila de λ se centra en su propio máximo. Los corrimientos por λ se guardan
               aparte (codifican la evolución de color del máximo).

Calidad (`check_peak`): el máximo no puede estar en el borde del rango con datos, y tiene que haber
al menos un dato antes y uno después dentro de ±`window` días (por defecto, la longitud de escala
temporal del GP). Sin eso el máximo es una extrapolación y el objeto (o la fila de λ) queda fuera.

Ancho (2026-11-25): el diagnóstico de residuos de Ic-BL mostró que el exceso de χ² crece lejos del
máximo (diversidad de ancho). `half_widths` mide t₋½ y t₊½ del pseudo-bolométrico para la variante
`bolstretch`, que además del máximo estira el tiempo de cada objeto.

Error de t_peak: semiancho del intervalo donde la curva supera (máximo − 1σ) del posterior; la σ
del pseudo-bolométrico ignora la covarianza entre λ.

No importa gpimg: trabaja sobre arreglos.
"""
import numpy as np

REF_WAVE = 5500.0
C_AA = 2.99792458e18  # Å/s
VARIANTS = ("bol", "band", "perlambda")
# Además de VARIANTS (no entra en la grilla por defecto): `bolstretch` = máximo de `bol` más un
# estiramiento del tiempo por objeto, s = t₊½ / mediana(t₊½) (ver `run_grid.stretch_factors`).
# `bolstretch2` (2026-11-25): dos estiramientos, s_r = t₋½ / mediana antes del máximo y
# s_d = t₊½ / mediana después; s_r = 1 si la subida no está observada.
STRETCH_VARIANTS = ("bolstretch", "bolstretch2")


def stretch_time(tau, s_rise, s_dec):
    """Tiempo desde el máximo en días físicos para un τ de la grilla: τ·s_rise antes, τ·s_dec después."""
    tau = np.asarray(tau, float)
    return np.where(tau < 0, tau * s_rise, tau * s_dec)


def unstretch_time(dt, s_rise, s_dec):
    """Inversa de `stretch_time`: τ para un tiempo físico desde el máximo."""
    dt = np.asarray(dt, float)
    return np.where(dt < 0, dt / s_rise, dt / s_dec)


def _refine(t, y, i):
    """Vértice de la parábola por los tres puntos alrededor de i."""
    if 0 < i < len(t) - 1:
        y0, y1, y2 = y[i - 1], y[i], y[i + 1]
        den = y0 - 2 * y1 + y2
        if den < 0:
            h = 0.5 * (y0 - y2) / den
            return t[i] + h * (t[i + 1] - t[i - 1]) / 2.0
    return t[i]


def curve_peak(t, y, s):
    """(t_peak, error, índice) de una curva con su σ."""
    t, y, s = (np.asarray(x, float) for x in (t, y, s))
    i = int(np.nanargmax(y))
    tp = _refine(t, y, i)
    above = y >= y[i] - s[i]
    # Tramo contiguo alrededor del máximo.
    lo = i
    while lo > 0 and above[lo - 1]:
        lo -= 1
    hi = i
    while hi < len(t) - 1 and above[hi + 1]:
        hi += 1
    err = max(0.5 * (t[hi] - t[lo]), 0.5 * float(np.median(np.diff(t))) if len(t) > 1 else 0.0)
    return float(tp), float(err), i


def half_widths(t, y, i):
    """(subida, caída) en días desde el máximo `i` hasta donde `y` cae a la mitad, interpolando
    linealmente; NaN si la curva no llega a la mitad dentro de `t` (no se extrapola).
    Son t₋½ y t₊½ de Prentice+16."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    half = 0.5 * y[i]

    def cross(idx):
        for a, b in zip(idx[:-1], idx[1:]):
            if y[b] <= half < y[a]:
                return t[a] + (half - y[a]) * (t[b] - t[a]) / (y[b] - y[a])
        return np.nan

    rise = cross(np.arange(i, -1, -1))
    dec = cross(np.arange(i, t.size))
    return float(t[i] - rise), float(dec - t[i])


def bol_curve(mean, var, wave):
    """L_bol(t) ≈ Σ_j L_nu(λ_j, t) nu_j Δlnλ_j y su σ (sin covarianzas)."""
    lnw = np.log(np.asarray(wave, float))
    dl = np.gradient(lnw) if lnw.size > 1 else np.ones(1)
    c = (C_AA / np.asarray(wave, float)) * np.abs(dl)
    return c @ mean, np.sqrt((c ** 2) @ var)


def check_peak(t_peak, i, n, t_data, window):
    """'' si el máximo es aceptable; si no, el motivo."""
    if i == 0 or i == n - 1:
        return "borde"
    t_data = np.asarray(t_data, float)
    before = np.any((t_data < t_peak) & (t_data >= t_peak - window))
    after = np.any((t_data > t_peak) & (t_data <= t_peak + window))
    if not before:
        return "sin_datos_antes"
    if not after:
        return "sin_datos_despues"
    return ""


def find_peaks(t, wave, mean, var, t_data, lnw_data, window, llam, ref_wave=REF_WAVE,
               bol_range=None):
    """Máximo según las tres variantes.

    `t`, `wave`: grilla fina (en reposo) donde se evaluó la imagen `mean`/`var` (n_λ, n_t), que
    debe cubrir solo el rango de tiempo con datos. Devuelve
    {"bol": (t_peak, err, motivo), "band": (...), "perlambda": (t_peaks[n_λ], errs, motivos[n_λ])}.
    Una fila de λ fuera de la cobertura de los datos (a más de `llam` en ln λ de toda banda)
    queda con motivo "fuera_de_lambda".
    """
    t, wave = np.asarray(t, float), np.asarray(wave, float)
    lnw = np.log(wave)
    lnw_data = np.asarray(lnw_data, float)
    covered = np.array([np.min(np.abs(lnw_data - l)) <= llam for l in lnw])
    out = {}

    # `bol_range` (2026-12-04): el pseudo-bolométrico solo en esas λ en reposo, para que el UV
    # temprano (ruptura, enfriamiento) no fije el máximo ni los anchos.
    bol = covered if bol_range is None else covered & (wave >= bol_range[0]) & (wave <= bol_range[1])
    if bol.any():
        fb, sb = bol_curve(mean[bol], var[bol], wave[bol])
        tp, e, i = curve_peak(t, fb, sb)
        out["bol"] = (tp, e, check_peak(tp, i, t.size, t_data, window))
        # Ancho del pseudo-bolométrico para `bolstretch` (2026-11-25): (t₋½, t₊½).
        out["bol_width"] = half_widths(t, fb, i)
    else:
        out["bol"] = (np.nan, np.nan, "fuera_de_lambda")
        out["bol_width"] = (np.nan, np.nan)

    j = int(np.argmin(np.abs(lnw - np.log(ref_wave))))
    if covered[j]:
        tp, e, i = curve_peak(t, mean[j], np.sqrt(var[j]))
        out["band"] = (tp, e, check_peak(tp, i, t.size, t_data, window))
    else:
        out["band"] = (np.nan, np.nan, "fuera_de_lambda")

    tps = np.full(wave.size, np.nan)
    errs = np.full(wave.size, np.nan)
    why = np.array(["fuera_de_lambda"] * wave.size, dtype=object)
    for j in np.flatnonzero(covered):
        tp, e, i = curve_peak(t, mean[j], np.sqrt(var[j]))
        tps[j], errs[j], why[j] = tp, e, check_peak(tp, i, t.size, t_data, window)
    out["perlambda"] = (tps, errs, why)
    return out
