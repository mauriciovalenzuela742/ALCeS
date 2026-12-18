"""Exporta un template NMF a SNANA como modelo NON1ASED (2026-11-26).

Por qué NON1ASED y no SIMSED: el modelo tiene k componentes en (ln λ, τ) más dos estiramientos por
objeto; una grilla SIMSED sobre (W₁…W_k, s_sub, s_caída) tendría 7 dimensiones. NON1ASED es el
formato del template que reemplaza (V19_SNIcBL, 6 SED) y se usa igual en `pipeline/models.yaml`:
un SED por objeto de entrenamiento, elegido al azar en cada SN simulada. Cada SED es la
reconstrucción W_i·H del objeto i (la parte observada y lo que el template predice donde no hay
datos), vuelta al tiempo físico con sus estiramientos, así que la población de SED conserva la
diversidad de luminosidad, color y ancho de la muestra.

Unidades (las de V19, verificado con pycoco_SN2009bb.SED: F_λ ≈ 0.095 en el máximo da M_V ≈ −18.5):
F_λ en erg/s/cm²/Å a 10 pc, fase en días en reposo desde el máximo pseudo-bolométrico.
Las imágenes del NMF ya están corregidas por la Vía Láctea y no por el host (decisión del
profesor): el SED incluye el enrojecimiento del host de cada objeto, así que la simulación no
debe agregar extinción del host.

Rango de λ: el template cubre 3300–8800 Å en reposo. Fuera de ese rango (`--extend v19`, por
defecto) se empalma la forma espectral media de las 6 Ic-BL de V19 en la misma fase, escalada
para coincidir con el template en el borde (3300 o 8800 Å). Es una extensión provisoria: sin ella
SNANA no puede simular bandas cuyo λ en reposo cae fuera del template (p. ej. g de LSST a
z > 0.45). Dentro de 3300–8800 Å el SED es suave (interpolación en ln λ de 20 filas): no tiene
líneas, lo que basta para fotometría de banda ancha.

Uso (en Leftraru, vía slurm/export_snana.sbatch):
    python nmf/export_snana.py --run nmf/out/icbl_alt/stretch2_sinslsn/icbl/bolstretch2_A \
        --k 5 --name ALCES_NMF_IcBL --out nmf/out/snana
Escribe `out/NON1ASED.<name>/` (NON1A.LIST, un .SED.gz por objeto, DOCUMENTATION.README,
params.csv, components.npz) y `out/SIMGEN_INCLUDE_<name>.INPUT`.
"""
import argparse
import gzip
import json
import os
import subprocess
import sys
import warnings

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import peak as peakmod  # noqa: E402
import uv_prior  # noqa: E402
import uvnir_fill  # noqa: E402
import wnmf  # noqa: E402

L_UNIT = 1e27                     # V en unidades de 1e27 erg/s/Hz (run_grid.L_UNIT)
C_AA = 2.99792458e18              # Å/s
PC_CM = 3.0856775814913673e18
FOUR_PI_D2 = 4.0 * np.pi * (10.0 * PC_CM) ** 2
V19_DIR = os.path.expanduser("~/SNDATA_ROOT/models/NON1ASED/NON1ASED.V19_CC+HostXT")
# Índice NON1A del primer SED. SNANA aborta en read_NON1A_LIST con índices de 4 cifras (9001,
# probado 2026-11-26); V19 usa 701–767, así que se parte en 801.
INDEX0 = 801


# ------------------------------------------------------------------------------------ modelo
def load_run(run, k=None, n_iter=1000):
    """W, H, etc. de una salida de `run_grid` (nmf.npz + summary.json). Con `k` distinto del
    elegido, rehace el ajuste final igual que `run_grid.run_config` (mismo α·wmed, semilla 0)."""
    z = np.load(os.path.join(run, "nmf.npz"), allow_pickle=False)
    with open(os.path.join(run, "summary.json"), encoding="utf-8") as f:
        summary = json.load(f)
    W, H = z["W"], z["H"]
    if k is not None and k != H.shape[0]:
        Wt = z["weights"]
        # run_grid calcula wmed antes de multiplicar por el peso de cada objeto.
        raw = Wt / z["obj_weight"][:, None]
        wmed = float(np.median(raw[Wt > 0]))
        W, H, _ = wnmf.fit(z["V"], Wt, k, n_iter=n_iter, tol=1e-8, alpha=summary["a"] * wmed)
        summary = dict(summary, k=k, k_rule=summary["k"])
    # Píxeles sin soporte (< MIN_OBJ objetos con datos cerca): desde 2026-12-02 se exportan
    # rellenos (`fill_template`) y la máscara `good` queda registrada; antes se rechazaban.
    return {"W": W, "H": H, "sns": z["sns"].astype(str), "t_grid": z["t_grid"],
            "wave": z["wave"], "stretch": z["stretch"], "groups": z["groups"].astype(str),
            "chi2_obj": z["chi2_obj"], "summary": summary,
            "good": z["good"].reshape(z["wave"].size, z["t_grid"].size)}


def fill_template(lnu, good, wave, logshape):
    """L_ν con los píxeles sin soporte rellenos, por columna τ:
    - entre dos filas medidas: interpolación de ln L_ν en ln λ;
    - fuera de las filas medidas: ln L_ν(λ) = ln L_ν(λ_e) + S(λ) − S(λ_e), con λ_e la fila medida
      más cercana y S = `logshape[:, i]` la forma espectral de referencia (ln F_ν) en esa columna.
    Una columna sin ninguna fila medida queda igual (y se informa aparte)."""
    out = lnu.copy()
    lnw = np.log(wave)
    floor = 1e-6 * float(np.nanmax(np.where(good, lnu, np.nan)))
    for i in range(lnu.shape[1]):
        g = np.flatnonzero(good[:, i])
        if g.size == 0 or g.size == lnu.shape[0]:
            continue
        ll = np.log(np.clip(lnu[g, i], floor, None))
        bad = np.flatnonzero(~good[:, i])
        lo, hi = g[0], g[-1]
        for j in bad:
            if lo < j < hi:
                out[j, i] = np.exp(np.interp(lnw[j], lnw[g], ll))
            else:
                e = lo if j < lo else hi
                out[j, i] = np.exp(np.log(max(lnu[e, i], floor)) + logshape[j, i] - logshape[e, i])
    return out


class V19LogShape:
    """ln F_ν(λ, fase) mediano de las Ic-BL de V19 en las λ `wave`, normalizado a 5500 Å, para
    rellenar píxeles sin soporte (`fill_template`). Donde ningún SED de V19 tiene datos se continúa
    con la razón del λ válido más cercano (F_ν plano respecto a él)."""

    def __init__(self, v19_dir, wave, smooth_aa=100.0, edge_trim=150.0, types=("Ic-BL",)):
        # `types`: tipos de NON1A.LIST cuya forma se usa (2026-12-08: antes siempre Ic-BL, también
        # para Ic, Ib…; cada clase pasa sus `v19_types` de classes.yaml).
        with open(os.path.join(v19_dir, "NON1A.LIST")) as f:
            files = [ln.split()[3] for ln in f
                     if ln.startswith("NON1A:") and ln.split()[2] in types]
        if not files:
            raise ValueError(f"V19LogShape: ningún SED de tipo {types} en {v19_dir}")
        self.seds = []
        for fn in files:
            path = os.path.join(v19_dir, fn)
            if not os.path.exists(path):
                path += ".gz"
            ph, lv, fl = read_sed(path)
            step = float(np.median(np.diff(lv)))
            fl = np.where(fl > 1e-8 * np.nanmax(fl), fl, np.nan)
            for r in fl:
                ok = np.flatnonzero(np.isfinite(r))
                if ok.size:
                    r[lv > lv[ok[-1]] - edge_trim] = np.nan
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                lf = np.log(_smooth(fl, int(round(smooth_aa / step))) * lv ** 2 / C_AA)
            g = np.array([np.interp(np.log(wave), np.log(lv), r) for r in lf])
            ref = np.array([np.interp(np.log(5500.0), np.log(lv), r) for r in lf])
            self.seds.append((ph, g - ref[:, None]))

    def __call__(self, phases):
        """(n_λ, n_fase)."""
        out = [_interp_rows(np.clip(phases, ph[0], ph[-1]), ph, r) for ph, r in self.seds]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(np.array(out), axis=0)                     # (n_fase, n_λ)
        for row in med:
            ok = np.flatnonzero(np.isfinite(row))
            if ok.size and ok.size < row.size:
                idx = np.arange(row.size)
                near = ok[np.argmin(np.abs(idx[:, None] - ok[None, :]), axis=1)]
                row[:] = row[near]
        return med.T


UV_TILT_REF = 2600.0  # Å: λ donde se fija la amplitud de la inclinación UV (cerca de UVW1/UVM2)


def uv_tilt(lnu, wave, lam0, dm):
    """Inclina L_ν bajo lam0 como una ley de potencia en λ (2026-12-07, extensión de z).

    Δm(λ) = dm · ln(lam0/λ) / ln(lam0/UV_TILT_REF) para λ < lam0 y 0 encima: vale dm en 2600 Å y es
    continua en lam0. dm > 0 hace el UV más débil (más rojo). lnu: (n_wave, n_tau), L_ν lineal.
    """
    w = np.asarray(wave, float)
    x = np.where(w < lam0, np.log(lam0 / w) / np.log(lam0 / UV_TILT_REF), 0.0)
    return lnu * 10.0 ** (-0.4 * dm * x)[:, None]


def uv_tilt_phase(lnu, wave, lam0, dm_t, lam_floor=None):
    """Como uv_tilt, pero con Δm(2600 Å) distinto en cada columna τ (calibración UV dependiente de la
    fase, plan UV A5, 2026-12-18): Δm(λ, τ) = dm_t[τ] · x(λ). lnu: (n_wave, n_tau). Bajo `lam_floor`
    x queda en su valor de lam_floor: los datos no llegan más al azul y la ley de potencia libre
    produce flujos absurdos (r9lo abortaba en SNANA, check_crazyFlux)."""
    w = np.asarray(wave, float)
    if lam_floor is not None:
        w = np.maximum(w, lam_floor)
    x = np.where(w < lam0, np.log(lam0 / w) / np.log(lam0 / UV_TILT_REF), 0.0)
    return lnu * 10.0 ** (-0.4 * x[:, None] * np.asarray(dm_t, float)[None, :])


def reconstruct(m, i):
    """L_ν [erg/s/Hz] del objeto i en (λ de la grilla, τ). Si H solo tiene los píxeles con soporte
    (`good`, corridas con máscara), el resto queda en 0 y lo reemplaza `fill_template`."""
    shape = (m["wave"].size, m["t_grid"].size)
    v = m["W"][i] @ m["H"]
    if v.size != shape[0] * shape[1]:
        full = np.zeros(shape[0] * shape[1])
        full[np.asarray(m["good"]).ravel()] = v
        v = full
    return v.reshape(shape) * L_UNIT


# ------------------------------------------------------------------------------------ V19
def read_sed(path):
    """(fases, λ, flujo[n_fase, n_λ]) de un SED de SNANA (texto o .gz)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        d = np.loadtxt([ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")])
    phases = np.unique(d[:, 0])
    lam = d[d[:, 0] == phases[0], 1]
    flux = np.array([d[d[:, 0] == p, 2] for p in phases])
    return phases, lam, flux


def _smooth(y, n):
    if n <= 1:
        return y
    ker = np.ones(n) / n
    return np.apply_along_axis(lambda r: np.convolve(r, ker, mode="same"), -1, y)


class V19Shape:
    """Forma media de las Ic-BL de V19 fuera del rango del template: log[F_ν(λ, p) / F_ν(borde, p)]
    con borde = `edges[0]` para λ azules y `edges[1]` para λ rojas, mediana entre los objetos.
    La fase se acota al rango de cada SED (antes del primero o después del último, la forma del
    extremo). F_λ de V19 se suaviza con una caja de `smooth_aa` Å antes de tomar el cociente."""

    def __init__(self, v19_dir, lam, edges, smooth_aa=100.0, edge_trim=150.0, types=("Ic-BL",)):
        with open(os.path.join(v19_dir, "NON1A.LIST")) as f:
            self.files = [ln.split()[3] for ln in f
                          if ln.startswith("NON1A:") and ln.split()[2] in types]
        if not self.files:
            raise ValueError(f"V19Shape: ningún SED de tipo {types} en {v19_dir}")
        self.lam, self.edges = lam, edges
        self.seds = []
        for fn in self.files:
            path = os.path.join(v19_dir, fn)
            if not os.path.exists(path):
                path += ".gz"
            ph, lv, fl = read_sed(path)
            step = float(np.median(np.diff(lv)))
            # Los SED de V19 valen 1e-12 (relleno) donde no tienen datos, p. ej. λ ≳ 10250 Å en
            # todas las Ic-BL: se tratan como faltantes (NaN) y no como flujo nulo.
            fl = np.where(fl > 1e-8 * np.nanmax(fl), fl, np.nan)
            # El borde rojo de los espectros mangleados trae un pico (≈10200 Å): se descartan los
            # últimos `edge_trim` Å con datos de cada fase.
            for r in fl:
                ok = np.flatnonzero(np.isfinite(r))
                if ok.size:
                    r[lv > lv[ok[-1]] - edge_trim] = np.nan
            fnu = _smooth(fl, int(round(smooth_aa / step))) * lv ** 2 / C_AA
            lf = np.log(fnu)
            # A la grilla `lam` y a los bordes, en ln λ.
            g = np.array([np.interp(np.log(lam), np.log(lv), r) for r in lf])
            e = np.array([np.interp(np.log(edges), np.log(lv), r) for r in lf])
            ref = np.where(lam[None, :] < edges[0], e[:, :1], e[:, 1:])
            self.seds.append((ph, g - ref))

    def __call__(self, phases):
        out = []
        for ph, r in self.seds:
            out.append(_interp_rows(np.clip(phases, ph[0], ph[-1]), ph, r))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)               # columnas todo-NaN
            med = np.nanmedian(np.array(out), axis=0)                     # (n_fase, n_λ)
        # Donde ningún SED tiene datos, se continúa con el valor válido más cercano en λ (F_ν
        # con la misma razón al borde que el último λ con datos).
        for row in med:
            ok = np.isfinite(row)
            if not ok.any():
                row[:] = 0.0
            elif not ok.all():
                row[~ok] = np.interp(np.flatnonzero(~ok), np.flatnonzero(ok), row[ok])
        return np.exp(med)


def _interp_rows(x, xp, fp):
    """Interpolación lineal en la primera dimensión de `fp` (n_xp, n) en los puntos `x`."""
    i = np.clip(np.searchsorted(xp, x) - 1, 0, xp.size - 2)
    f = np.clip((x - xp[i]) / (xp[i + 1] - xp[i]), 0.0, 1.0)
    return fp[i] * (1 - f)[:, None] + fp[i + 1] * f[:, None]


# ------------------------------------------------------------------------------------ subida
# Subida física (2026-11-27). Problema: en τ = −30 la reconstrucción W·H todavía tiene flujo (en 48
# de 100 objetos, mediana 16% del máximo), porque ahí hay pocos objetos con datos, el NMF no tiene
# un prior de "sin luz antes de la explosión" y las alertas de ZTF no traen no-detecciones. SNANA
# empieza la curva en la primera fase del SED, así que la curva simulada saltaba de 0 a ese flujo.
# Arreglo (opción A, en el exportador): antes de una época τ_m bien respaldada se reemplaza el
# template por una ley de potencia que vale 0 en la explosión τ_exp:
#     L_ν(λ, τ) = L_ν(λ, τ_m) · ((τ − τ_exp) / (τ_m − τ_exp))^n   (τ_exp < τ < τ_m),  0 si τ ≤ τ_exp.
# - τ_m: desde el máximo de la curva pseudo-bolométrica del template (Σ L_ν ν Δlnλ, como
#   `peak.bol_curve`) hacia atrás, la primera época de la grilla tal que la curva sube
#   monótonamente desde ella hasta el máximo y su flujo es ≥ `frac` del máximo. τ_m ≤ 0.
# - τ_exp: la ley de potencia tiene en τ_m el mismo valor y la misma pendiente logarítmica que el
#   template: d ln L/dτ = n / (τ_m − τ_exp) ⇒ τ_exp = τ_m − n / (d ln L_bol/dτ)(τ_m), con la
#   derivada por diferencia hacia adelante en la grilla. Si la pendiente es ≤ 0 o τ_m − τ_exp cae
#   fuera de `DT_RISE_OK`, se usa la mediana de τ_m − τ_exp de los objetos válidos.
# - Tope físico (2026-11-28): la explosión no puede quedar más de `--rise-max` días físicos antes
#   del máximo (25 d por defecto; Ic-BL bien muestreadas suben en ~10–20 d). En τ el tope es
#   `tmax` = rise_max / s_sub: τ_m se corre hacia el máximo si queda antes de −tmax + 2 d, una
#   pendiente que da τ_exp < −tmax se trata como inválida, y el fallback se recorta a −tmax.
# - Aproximación: la forma espectral de la subida es la de τ_m (solo cambia la escala); el color de
#   la subida temprana no está en los datos de todos modos.
DT_RISE_OK = (2.0, 40.0)   # rango aceptado de τ_m − τ_exp [d en τ]


def bol_tau(lnu, wave):
    """Curva pseudo-bolométrica del template en la grilla τ (misma fórmula que `peak.bol_curve`)."""
    return peakmod.bol_curve(lnu, np.zeros_like(lnu), wave)[0]


def rise_params(tau, lbol, n=2.0, frac=0.3, tmax=np.inf):
    """(τ_m, τ_exp, válido). τ_exp = NaN y válido = False si la pendiente no sirve o si da
    τ_exp < −`tmax` (tope de la duración de la subida, en unidades de τ)."""
    tau, lbol = np.asarray(tau, float), np.asarray(lbol, float)
    neg = np.flatnonzero(tau <= 0)
    ipk = int(neg[np.argmax(lbol[neg])]) if neg.size else 0
    im = ipk
    top = lbol[ipk]
    while im > 0 and lbol[im - 1] < lbol[im] and lbol[im - 1] >= frac * top:
        im -= 1
    while im < ipk and tau[im] < -tmax + DT_RISE_OK[0]:
        im += 1
    tau_m = float(tau[im])
    if im + 1 >= tau.size or lbol[im] <= 0 or lbol[im + 1] <= 0:
        return tau_m, np.nan, False
    slope = (np.log(lbol[im + 1]) - np.log(lbol[im])) / (tau[im + 1] - tau[im])
    if not np.isfinite(slope) or slope <= 0:
        return tau_m, np.nan, False
    dt = n / slope
    if not (DT_RISE_OK[0] <= dt <= min(DT_RISE_OK[1], tau_m + tmax)):
        return tau_m, np.nan, False
    return tau_m, tau_m - dt, True


EXPLOSION_OK = ("fit", "taddia19", "cota")

# ------------------------------------------------------------------- función de luminosidad
# La muestra está limitada en magnitud: a igual volumen sobran las Ic-BL brillantes. Con pesos
# 1/V_max (Schmidt 1968) cada SED pesa como el inverso del volumen en que su survey lo habría
# visto (2026-12-02). Límites en el máximo, aproximados: ZTF BTS clasifica todo lo que llega a
# m ≤ 18.5 (Fremling+20, Perley+20); (i)PTF Ic-BL sin selección por galaxia, ~20.5 en R
# (Taddia+19); CfA y CSP siguieron SN descubiertas mayormente por búsquedas de galaxias
# cercanas, ~18. Sin corrección K (z ≲ 0.1) y con la magnitud en 6400 Å del SED (≈ r).
MLIM_DEFAULT = "ZTF=18.5,PTF=20.5,CfA=18.0,CSP=18.0"
H0, OM = 70.0, 0.315
C_KMS = 299792.458


def parse_mlim(text):
    return {k.strip(): float(v) for k, v in (p.split("=") for p in text.split(",") if p.strip())}


def _comoving_table(zmax=3.0, n=6000):
    z = np.linspace(0, zmax, n)
    ez = np.sqrt(OM * (1 + z) ** 3 + 1 - OM)
    dc = np.concatenate([[0], np.cumsum(0.5 * (1 / ez[1:] + 1 / ez[:-1]) * np.diff(z))])
    dc *= C_KMS / H0                                                   # Mpc
    mu = 5 * np.log10(np.clip(dc * (1 + z), 1e-9, None)) + 25
    return z, dc, mu


def vmax_weights(M, surveys, mlim, wcap=10.0):
    """(pesos que suman 1, V_max en Mpc³ por unidad de ángulo sólido). Dentro de cada survey
    w ∝ 1/V_max con tope `wcap` × mediana; cada survey conserva su fracción de objetos."""
    z, dc, mu = _comoving_table()
    M = np.asarray(M, float)
    surveys = np.asarray(surveys, object)
    lim = np.array([mlim.get(str(s), np.nan) for s in surveys])
    if np.isnan(lim).any():
        missing = sorted({str(s) for s, l in zip(surveys, lim) if np.isnan(l)})
        raise ValueError(f"sin magnitud límite para los surveys {missing}; agregarlos a --mlim")
    dmax = np.interp(lim - M, mu[1:], dc[1:])                        # mu crece con z
    vmax = dmax ** 3 / 3.0
    w = np.zeros(M.size)
    for s in np.unique(surveys):
        sel = surveys == s
        ws = 1.0 / vmax[sel]
        ws = np.minimum(ws, wcap * np.median(ws))
        w[sel] = ws / ws.sum() * sel.sum() / M.size
    return w, vmax


def weighted_median(x, w):
    x, w = np.asarray(x, float), np.asarray(w, float)
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return float(x[o][np.searchsorted(c, 0.5 * c[-1])])


def explosion_taus(path, m, c=None):
    """Fecha de explosión medida en unidades de τ (2026-12-02).

    `path` es `explosion.csv` de `assemble/explosion_epochs.py` (t_rise_rest: días en reposo desde
    la explosión hasta el máximo pseudo-bolométrico de la misma corrida). Antes del máximo la fase
    física es τ · s_sub, así que τ_exp = −t_rise / s_sub. Sin fecha, τ_exp = −c · t₋½,ref, con
    c = mediana de t_rise / t₋½ de los objetos con ambas cosas y t₋½,ref = mediana de t₋½ / s_sub
    (el ancho de subida de referencia de la corrida).
    Devuelve ({sn: (τ_exp, método)}, c, τ_exp sin fecha)."""
    ex = pd.read_csv(path).set_index("sn")
    s_r = {str(sn): float(st[0]) for sn, st in zip(m["sns"], m["stretch"])}
    ok = ex[ex["method"].isin(EXPLOSION_OK) & (ex["t_rise_rest"] > 0)]
    both = ok[np.isfinite(ok["t_rise_half"])]
    if c is None:
        c = float((both["t_rise_rest"] / both["t_rise_half"]).median())
    half = ex[np.isfinite(ex["t_rise_half"])]
    ref = float(np.median([h / s_r[sn] for sn, h in half["t_rise_half"].items() if sn in s_r]))
    measured = {sn: (-float(r.t_rise_rest) / s_r[sn], r.method) for sn, r in ok.iterrows()
                if sn in s_r}
    return measured, c, -c * ref


def match_epoch(tau, tau_m, tau_exp, gap=DT_RISE_OK[0]):
    """τ_m de empalme al menos `gap` d (en τ) después de τ_exp: si la explosión medida cae justo
    antes de τ_m, se empalma en la primera época de la grilla ≥ τ_exp + gap (y ≤ 0)."""
    if tau_m >= tau_exp + gap:
        return tau_m
    later = tau[(tau >= tau_exp + gap) & (tau <= 0)]
    return float(later[0]) if later.size else float(tau[np.argmin(np.abs(tau))])


def apply_rise(lnu, tau, tau_m, tau_exp, n=2.0, step=0.5, pre=3.0):
    """(τ nueva, L_ν nueva): épocas originales desde τ_m, más una subida fina (paso `step`) desde
    τ_exp, y dos épocas de flujo 0 (τ_exp − `pre` y τ_exp)."""
    tau = np.asarray(tau, float)
    im = int(np.argmin(np.abs(tau - tau_m)))
    keep = tau >= tau[im] - 1e-9
    fine = np.arange(tau_exp + step, tau[im] - 1e-6, step)
    t_new = np.concatenate([[tau_exp - pre, tau_exp], fine, tau[keep]])
    x = np.clip((t_new - tau_exp) / (tau[im] - tau_exp), 0.0, None)
    scale = np.where(t_new <= tau_exp, 0.0, x ** n)
    rise = lnu[:, [im]] * scale[None, :]
    out = np.where((t_new < tau[im] - 1e-9)[None, :], rise, 0.0)
    out[:, -keep.sum():] = lnu[:, keep]
    return t_new, out


# ------------------------------------------------------------------------------------ SED
def sed_object(lnu, wave, tau, s_r, s_d, lam, extend=None):
    """(fase física, F_λ a 10 pc en `lam`). `lnu` en (wave, τ); `extend(phases)` devuelve la
    forma fuera de [wave[0], wave[-1]] (ver `V19Shape`); sin `extend`, flujo 0 fuera.
    Las épocas con L_ν = 0 en todas las λ (antes de la explosión) quedan en 0 exacto."""
    phase = peakmod.stretch_time(tau, s_r, s_d)
    floor = 1e-6 * float(np.nanmax(lnu))
    ll = np.log(np.clip(lnu, floor, None))                           # (n_w, n_t)
    inside = (lam >= wave[0]) & (lam <= wave[-1])
    out = np.zeros((tau.size, lam.size))
    for it in range(tau.size):
        out[it, inside] = np.exp(np.interp(np.log(lam[inside]), np.log(wave), ll[:, it]))
    if extend is not None:
        shape = extend(phase)                                         # (n_t, n_λ)
        blue, red = lam < wave[0], lam > wave[-1]
        out[:, blue] = np.exp(ll[0])[:, None] * shape[:, blue]
        out[:, red] = np.exp(ll[-1])[:, None] * shape[:, red]
    out[~(np.asarray(lnu) > 0).any(axis=0)] = 0.0
    flam = out * C_AA / lam[None, :] ** 2 / FOUR_PI_D2
    return phase, flam


def write_sed(path, phase, lam, flam, header):
    """SED de SNANA. Las fases se escriben con 3 decimales; SNANA exige que sean estrictamente
    crecientes y que cada una tenga la grilla completa de λ, así que se ordenan y se descartan las
    que quedan repetidas tras redondear (2026-12-06: dos τ distintos de la subida pueden caer en el
    mismo día físico)."""
    phase, flam = np.asarray(phase, float), np.asarray(flam)
    order = np.argsort(phase, kind="stable")
    phase, flam = phase[order], flam[order]
    keep = np.r_[True, np.diff(np.round(phase, 3)) > 0]
    phase, flam = phase[keep], flam[keep]
    with gzip.open(path, "wt", encoding="utf-8") as f:
        for h in header:
            f.write(f"# {h}\n")
        for p, row in zip(phase, flam):
            for lv, v in zip(lam, row):
                f.write(f"{p:9.3f} {lv:8.1f} {v:.5E}\n")


def abs_mag(flam, lam, at):
    """Magnitud AB absoluta monocromática en `at` Å por fase (F_λ a 10 pc)."""
    f = np.array([np.interp(at, lam, r) for r in flam])
    fnu = f * at ** 2 / C_AA
    return -2.5 * np.log10(np.clip(fnu, 1e-40, None)) - 48.6


def _git_rev():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=HERE,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return "?"


SIMGEN = """# {name}: template NMF de Ic-BL (ALCeS, research/templates_nmf), {date}.
# {n} SED NON1ASED, uno por objeto de entrenamiento (reconstrucción W·H con sus estiramientos).
# Configuración: {variant}, caso {case}, k = {k}, alpha = {a}, tau en [{t0:g}, {t1:g}] d; commit {rev}.
# Luminosidad: la de cada objeto (L_nu absoluta con su distancia), sin corrección del host, así que
#   MAGOFF = 0 y MAGSMEAR = 0, y la simulación no debe sumar extinción del host.
#   La muestra (ZTF BTS, PTF, CSP, CfA) está limitada en magnitud: la función de luminosidad está
#   sesgada a objetos brillantes (pendiente de corregir o de ajustar MAGOFF/MAGSMEAR).
# Tasa: la misma de V19_SNIcBL (CC_S15 x 0.011); WGT iguales (suman 1).
GENMODEL:  NON1ASED
PATH_NON1ASED:  {path}
DNDZ:  CC_S15
DNDZ_ALLSCALE:  0.011
GENRANGE_REDSHIFT: 0.011  1.50
GENRANGE_TREST:  {trest0:g} {trest1:g}
MINSLOPE_EXTRAPMAG_LATE: 0.01
NON1A_KEYS: 5
                INDEX   WGT    MAGOFF   MAGSMEAR  SNTYPE
{lines}
"""


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="salida de run_grid (nmf.npz, summary.json)")
    ap.add_argument("--k", type=int, default=None, help="rehacer el ajuste final con este k")
    ap.add_argument("--name", default="ALCES_NMF_IcBL")
    ap.add_argument("--case", default="A")
    ap.add_argument("--sntype", type=int, default=35)
    ap.add_argument("--index0", type=int, default=INDEX0, help="índice NON1A del primer SED")
    ap.add_argument("--lam-min", type=float, default=1600.0)
    ap.add_argument("--lam-max", type=float, default=11000.0)
    ap.add_argument("--dlam", type=float, default=10.0)
    ap.add_argument("--extend", choices=["v19", "none"], default="v19")
    ap.add_argument("--v19-dir", default=V19_DIR)
    ap.add_argument("--v19-types", nargs="+", default=["Ic-BL"],
                    help="tipos de V19 cuya forma rellena y extiende el template (v19_types de "
                         "classes.yaml; 2026-12-08: antes fijo en Ic-BL)")
    ap.add_argument("--uv-prior", choices=["v19", "cmfgen"], default="v19",
                    help="forma bajo --uv-join: la de V19 (o --fill-spectra) o la de los modelos "
                         "CMFGEN de Dessart+20 (uv_prior.py; tarea U2, 2026-12-08)")
    ap.add_argument("--cmfgen-dir", default=None,
                    help="directorio con *_list y *.fl de CMFGEN, o tabla .npz de uv_prior.py")
    ap.add_argument("--cmfgen-models", nargs="+", default=None,
                    help="modelos CMFGEN, p. ej. he9 he10 he11 he12 (Ic) o he4 … he8 (Ib)")
    ap.add_argument("--uv-join", type=float, default=3300.0,
                    help="λ [Å] bajo el cual manda la forma de CMFGEN (--uv-prior cmfgen)")
    ap.add_argument("--fill-spectra", default=None,
                    help="tabla de uvnir_fill.py: relleno con espectros UV/NIR en vez de V19")
    ap.add_argument("--fill-ebv", choices=["mw", "total"], default="mw")
    ap.add_argument("--uv-trust", type=float, default=None,
                    help="λ [Å]: bajo este λ en reposo el NMF no se usa y se rellena con la forma "
                         "empírica (fill_template), anclada en la primera fila ≥ λ (2026-12-06: "
                         "el UV de W·H casi no tiene datos y cambia con k)")
    ap.add_argument("--uv-tilt", type=float, default=0.0,
                    help="Δm [mag] en 2600 Å bajo --uv-trust (ley de potencia; uv_tilt). Variantes "
                         "para medir cuánto depende la estimación de z del UV extrapolado (2026-12-07)")
    ap.add_argument("--uv-tilt-sigma", type=float, default=0.0,
                    help="dispersión gaussiana por objeto de ese Δm [mag], sumada a --uv-tilt")
    ap.add_argument("--uv-tilt-seed", type=int, default=0)
    ap.add_argument("--uv-calib", default=None,
                    help="JSON de nmf/uv_calib.py: Δm(2600 Å, t) = c0 + c1·t bajo --uv-trust, con t la "
                         "fase física de cada objeto (plan UV A5, 2026-12-18)")
    ap.add_argument("--uv-calib-scatter", action="store_true",
                    help="suma a cada SED un ε ~ N(0, σ_int) fijo (diversidad UV de la población)")
    ap.add_argument("--uv-calib-eps-from", choices=["gauss", "objects"], default="gauss",
                    help="con --uv-calib-scatter: gauss = N(0, σ_int) recortada; objects = cada SED toma al "
                         "azar el ε de una de las Ic-BL observadas (eps_obj del JSON), sin recorte")
    ap.add_argument("--uv-calib-shift", type=float, default=0.0,
                    help="desplaza c0 en este múltiplo de c0_err (variantes de la media)")
    ap.add_argument("--uv-calib-seed", type=int, default=9)
    ap.add_argument("--uv-calib-clip", type=float, default=2.0,
                    help="recorta ε por SED a ±clip·σ_int (como MAGSMEAR en SNANA)")
    ap.add_argument("--uv-calib-lam-floor", type=float, default=2000.0,
                    help="λ [Å] bajo el cual la inclinación calibrada deja de crecer (sin datos)")
    ap.add_argument("--rise",choices=["powerlaw", "none"], default="powerlaw",
                    help="powerlaw: subida (τ − τ_exp)^n pegada al template en τ_m (2026-11-27)")
    ap.add_argument("--rise-n", type=float, default=2.0)
    ap.add_argument("--rise-match", type=float, default=0.3,
                    help="τ_m: primera época con flujo ≥ esta fracción del máximo en la subida "
                         "monótona del pseudo-bolométrico")
    ap.add_argument("--rise-max", type=float, default=25.0,
                    help="máximo de días físicos entre la explosión y el máximo (2026-11-28)")
    ap.add_argument("--explosion", default=None,
                    help="explosion.csv de assemble/explosion_epochs.py: τ_exp medido por objeto "
                         "(−t_rise / s_sub) y, sin fecha, τ_exp = −c · t₋½ de referencia "
                         "(2026-12-02); reemplaza la regla de la pendiente")
    ap.add_argument("--rise-c", type=float, default=None,
                    help="c = t_rise / t₋½ (por defecto, la mediana de --explosion)")
    ap.add_argument("--lf", choices=["none", "vmax"], default="none",
                    help="pesos de los SED: iguales (none) o 1/V_max por survey (2026-12-02)")
    ap.add_argument("--mlim", default=MLIM_DEFAULT,
                    help="magnitud límite en el máximo por survey, 'ZTF=18.5,PTF=20.5,...'")
    ap.add_argument("--wcap", type=float, default=10.0,
                    help="tope del peso 1/V_max: este múltiplo de la mediana del survey")
    ap.add_argument("--path-in-include", default=None,
                    help="PATH_NON1ASED del include (por defecto, el directorio de salida)")
    ap.add_argument("--out", default=os.path.join(HERE, "out", "snana"))
    args = ap.parse_args(argv)

    m = load_run(args.run, args.k)
    s = m["summary"]
    wave, tau = m["wave"], m["t_grid"]
    lam = np.arange(args.lam_min, args.lam_max + 1e-9, args.dlam)
    if args.extend == "none":
        lam = lam[(lam >= wave[0]) & (lam <= wave[-1])]
        extend = None
    else:
        extend = V19Shape(args.v19_dir, lam, (float(wave[0]), float(wave[-1])),
                          types=tuple(args.v19_types))

    d = os.path.join(os.path.abspath(args.out), f"NON1ASED.{args.name}")
    os.makedirs(d, exist_ok=True)
    rev = _git_rev()
    rows, lines, listing = [], [], []
    wgt = 1.0 / len(m["sns"])
    lnus = [reconstruct(m, i) for i in range(len(m["sns"]))]
    good = m["good"]
    if args.uv_trust is not None:
        good = good.copy()
        good[wave < args.uv_trust, :] = False
        m = dict(m, good=good)
        print(f"--uv-trust {args.uv_trust:g}: {int((wave < args.uv_trust).sum())} filas λ bajo "
              f"ese límite se rellenan con la forma empírica")
    if not good.all():
        # Píxeles sin soporte: forma de V19 anclada en la fila medida más cercana (por objeto, con
        # su fase física). La máscara va a components.npz y la cobertura por fila al README.
        logshape = V19LogShape(args.v19_dir, wave, types=tuple(args.v19_types))
        if args.fill_spectra:
            logshape = uvnir_fill.EmpiricalLogShape(logshape, pd.read_csv(args.fill_spectra), wave,
                                                    ebv=args.fill_ebv)
        if args.uv_prior == "cmfgen":
            if not (args.cmfgen_dir and args.cmfgen_models):
                ap.error("--uv-prior cmfgen necesita --cmfgen-dir y --cmfgen-models")
            logshape = uv_prior.CMFGENLogShape(logshape, args.cmfgen_dir, args.cmfgen_models,
                                               wave, lam_join=args.uv_join)
            print(f"UV bajo {args.uv_join:g} Å: forma CMFGEN de {' '.join(args.cmfgen_models)}")
        for i in range(len(lnus)):
            s_r, s_d = (float(x) for x in m["stretch"][i])
            lnus[i] = fill_template(lnus[i], good, wave,
                                    logshape(peakmod.stretch_time(tau, s_r, s_d)))
        empty = int((~good.any(axis=0)).sum())
        print(f"relleno: {int((~good).sum())} de {good.size} píxeles sin soporte; "
              f"columnas τ sin ninguna fila medida: {empty}")
    dm_uv = np.zeros(len(lnus))
    if args.uv_tilt or args.uv_tilt_sigma:
        if args.uv_trust is None:
            ap.error("--uv-tilt necesita --uv-trust (λ desde donde se inclina)")
        rng = np.random.default_rng(args.uv_tilt_seed)
        dm_uv = args.uv_tilt + args.uv_tilt_sigma * rng.standard_normal(len(lnus))
        lnus = [uv_tilt(l, wave, args.uv_trust, d) for l, d in zip(lnus, dm_uv)]
        print(f"inclinación UV: Δm(2600 Å) media {dm_uv.mean():+.2f}, dispersión {dm_uv.std():.2f}")
    eps_uv = np.zeros(len(lnus))
    if args.uv_calib:
        if args.uv_trust is None:
            ap.error("--uv-calib necesita --uv-trust (λ desde donde se calibra)")
        cal = json.load(open(args.uv_calib, encoding="utf-8"))
        c0 = float(cal["c0"]) + args.uv_calib_shift * float(cal.get("c0_err") or 0.0)
        c1, sig = float(cal.get("c1") or 0.0), float(cal.get("sigma_int") or 0.0)
        t_lo, t_hi = float(cal.get("t_min", -10.0)), float(cal.get("t_max", 30.0))
        rng_c = np.random.default_rng(args.uv_calib_seed)
        if args.uv_calib_scatter and args.uv_calib_eps_from == "objects":
            pool = np.array(sorted((cal.get("eps_obj") or {}).values()), float)
            if pool.size == 0:
                ap.error("--uv-calib-eps-from objects necesita eps_obj en el JSON (uv_calib.py --add-eps)")
            eps_uv = rng_c.choice(pool, len(lnus))
        elif args.uv_calib_scatter:
            eps_uv = sig * np.clip(rng_c.standard_normal(len(lnus)), -args.uv_calib_clip, args.uv_calib_clip)
        for i in range(len(lnus)):
            s_r, s_d = (float(x) for x in m["stretch"][i])
            t = np.clip(peakmod.stretch_time(tau, s_r, s_d), t_lo, t_hi)
            lnus[i] = uv_tilt_phase(lnus[i], wave, args.uv_trust, c0 + c1 * t + eps_uv[i],
                                    lam_floor=args.uv_calib_lam_floor)
        print(f"calibración UV {args.uv_calib}: c0 {c0:+.2f}, c1 {c1:+.3f}/d, ε por SED "
              f"{('de ' + str(len(set(eps_uv))) + ' objetos' if args.uv_calib_eps_from == 'objects' else 'N(0, ' + format(sig, '.2f') + ')') if args.uv_calib_scatter else 'no'}")
    tmaxs = [args.rise_max / float(m["stretch"][i][0]) for i in range(len(lnus))]
    rise = [rise_params(tau, bol_tau(l, wave), args.rise_n, args.rise_match, tm)
            for l, tm in zip(lnus, tmaxs)]
    ok_dt = [tm - te for tm, te, ok in rise if ok]
    dt_med = float(np.median(ok_dt)) if ok_dt else 15.0
    measured, c_rise, tau_exp_calib = {}, np.nan, np.nan
    if args.explosion:
        measured, c_rise, tau_exp_calib = explosion_taus(args.explosion, m, args.rise_c)
    phase0 = []
    for i, sn in enumerate(m["sns"]):
        s_r, s_d = (float(x) for x in m["stretch"][i])
        lnu, tau_i = lnus[i], tau
        tau_m, tau_exp, ok = rise[i]
        source = "pendiente" if ok else "mediana"
        if args.rise == "powerlaw":
            if args.explosion:
                tau_exp, source = measured.get(sn, (tau_exp_calib, "c_calib"))
                tau_exp = min(tau_exp, -3.0)
                tau_m = match_epoch(tau, tau_m, tau_exp)
                ok = source != "c_calib"
            elif not ok:
                tau_exp = max(tau_m - dt_med, -tmaxs[i])
                tau_exp = min(tau_exp, tau_m - DT_RISE_OK[0])
            tau_i, lnu = apply_rise(lnu, tau, tau_m, tau_exp, args.rise_n)
        phase, flam = sed_object(lnu, wave, tau_i, s_r, s_d, lam, extend)
        phase0.append(float(phase[0]))
        fn = f"nmf_{sn}.SED"
        write_sed(os.path.join(d, fn + ".gz"), phase, lam, flam,
                  [f"{fn}: reconstruccion NMF (k = {s['k']}) de {sn}; F_lambda [erg/s/cm2/A] a 10 pc",
                   f"fase en reposo desde el maximo pseudo-bolometrico; s_sub {s_r:.3f}, "
                   f"s_caida {s_d:.3f}; {args.name}, commit {rev}"])
        idx = args.index0 + i
        listing.append(f"NON1A:  {idx}  Ic-BL  {fn}")
        mB, mV, mR = (abs_mag(flam, lam, a) for a in (4400.0, 5500.0, 6400.0))
        j = int(np.argmin(mV))
        rows.append({"index": idx, "sn": sn, "group": m["groups"][i], "s_rise": s_r,
                     "s_dec": s_d, "chi2_obj": float(m["chi2_obj"][i]),
                     "M4400_peak": float(mB.min()), "M5500_peak": float(mV[j]),
                     "M6400_peak": float(mR.min()), "phase_M5500_peak": float(phase[j]),
                     "c4400_6400_at_peak": float(mB[j] - mR[j]),
                     **({"tau_m": tau_m, "tau_exp": float(tau_exp),
                         "t_exp_phys": float(peakmod.stretch_time(tau_exp, s_r, s_d)),
                         "rise_fallback": not ok, "rise_source": source}
                        if args.rise == "powerlaw" else {}),
                     **{f"W{c + 1}": float(w) for c, w in enumerate(m["W"][i])}})
    with open(os.path.join(d, "NON1A.LIST"), "w", encoding="utf-8") as f:
        f.write(f"# {args.name}: template NMF de Ic-BL (ALCeS); ver DOCUMENTATION.README\n")
        f.write("\n".join(listing) + "\n")
    params = pd.DataFrame(rows)
    params["weight"] = wgt
    if args.uv_tilt or args.uv_tilt_sigma:
        params["uv_dm26"] = dm_uv
    if args.uv_calib:
        params["uv_calib_eps"] = eps_uv
    if args.lf == "vmax":
        objs = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(args.run)), "objects.csv"),
                           dtype={"sn": str}).drop_duplicates("sn").set_index("sn")
        params["survey"] = params["sn"].map(objs["survey"])
        params["weight"], params["vmax"] = vmax_weights(params["M6400_peak"], params["survey"],
                                                        parse_mlim(args.mlim), args.wcap)
        w = params["weight"].to_numpy()
        print(f"pesos 1/V_max: N efectivo {1 / np.sum(w ** 2):.1f} de {len(w)}; M6400 mediana "
              f"sin peso {params['M6400_peak'].median():.2f}, con peso "
              f"{weighted_median(params['M6400_peak'], w):.2f}")
    for r in params.itertuples():
        lines.append(f"NON1A:          {r.index}  {r.weight:.6f}    0.00      0.00    "
                     f"{args.sntype}  ## Ic-BL    {r.sn}")
    params.to_csv(os.path.join(d, "params.csv"), index=False, float_format="%.5g")
    np.savez_compressed(os.path.join(d, "components.npz"), H=m["H"], W=m["W"], sns=m["sns"],
                        wave=wave, tau=tau, stretch=m["stretch"], good=m["good"])
    frac = m["good"].mean(axis=1)
    measured = wave[frac >= 0.5]
    cov_txt = ("todos los pixeles con datos (>= MIN_OBJ objetos)" if m["good"].all() else
               f"{100 * m['good'].mean():.0f}% de los pixeles con datos; filas con >= 50% medido: "
               f"{measured.min():.0f}-{measured.max():.0f} A" if measured.size else "ninguna fila "
               "con >= 50% medido") + ("" if m["good"].all() else
                                        "; el resto relleno con " + (
        f"espectros UV/NIR de Ic-BL (uvnir_fill, extincion {args.fill_ebv}) sobre la forma de V19"
        if args.fill_spectra else "la forma mediana de las Ic-BL de V19")
        + ", anclada en la fila medida mas cercana (fill_template)")
    trest0 = float(np.floor(min(phase0))) - 1.0
    rise_txt = (f"subida en ley de potencia (n = {args.rise_n:g}) desde la explosion, empalmada "
                f"en tau_m (flujo >= {args.rise_match:g} del maximo); {int((~params['rise_fallback']).sum())}"
                f" con tau_exp de la pendiente, el resto con la mediana (tau_m - tau_exp = {dt_med:.1f} d); "
                f"explosion a lo sumo {args.rise_max:g} d fisicos antes del maximo"
                if args.rise == "powerlaw" else "sin subida agregada (empieza en tau = "
                f"{tau[0]:g} con el flujo del template)")
    if args.rise == "powerlaw" and args.explosion:
        cnt = params["rise_source"].value_counts().to_dict()
        rise_txt = (f"subida en ley de potencia (n = {args.rise_n:g}) desde la explosion, empalmada "
                    f"en tau_m (flujo >= {args.rise_match:g} del maximo). Explosion medida en "
                    f"{len(params) - cnt.get('c_calib', 0)} objetos ({cnt}): ajuste a la subida "
                    f"con ATLAS forzado y alertas/no detecciones de ALeRCE (ZTF) o Taddia+19 "
                    f"(PTF); sin fecha: tau_exp = -c t_half_ref = {tau_exp_calib:.1f} "
                    f"(c = t_rise / t_half = {c_rise:.2f}, mediana de la muestra)")
    ext_txt = ("forma media de las Ic-BL de V19 empalmada en el borde (provisorio)" if extend
               else "sin flujo")
    lf_txt = ("Muestra limitada en magnitud: funcion de luminosidad sesgada a objetos brillantes "
              "(pesos iguales)." if args.lf == "none" else
              f"Pesos 1/V_max por survey (limites {args.mlim}, tope {args.wcap:g} x mediana) para "
              f"corregir la seleccion en magnitud; N efectivo "
              f"{1 / np.sum(params['weight'] ** 2):.0f} de {len(params)}.")
    with open(os.path.join(d, "DOCUMENTATION.README"), "w", encoding="utf-8") as f:
        f.write(f"""DOCUMENTATION:
  PURPOSE: template NMF de SN Ic-BL para simulacion (ALCeS, research/templates_nmf)
  REF:
  - AUTHOR: ALCeS (borrador interno, sin publicar)
  NOTES:
  - Un SED por objeto de entrenamiento ({len(m['sns'])}): reconstruccion W_i H del NMF
    (k = {s['k']}, alpha = {s['a']}, variante {s['variant']}, caso {args.case}) en tau entre
    {tau[0]:g} y {tau[-1]:g} d, vuelta al tiempo fisico con los estiramientos del objeto.
  - Antes del maximo: {rise_txt}.
  - F_lambda en erg/s/cm2/A a 10 pc; fase en reposo desde el maximo pseudo-bolometrico.
  - Corregido por la Via Lactea; NO corregido por el host (no sumar extincion del host).
  - lambda del template: {wave[0]:.0f}-{wave[-1]:.0f} A; fuera de ese rango: {ext_txt}.
  - Cobertura con datos: {cov_txt}.
  - Dentro del rango el SED es suave (sin lineas): sirve para fotometria de banda ancha.
  - {lf_txt}
  - commit {rev}; salida de run_grid: {os.path.abspath(args.run)}
DOCUMENTATION_END:
""")
    include = os.path.join(os.path.abspath(args.out), f"SIMGEN_INCLUDE_{args.name}.INPUT")
    with open(include, "w", encoding="utf-8") as f:
        f.write(SIMGEN.format(name=args.name, date=pd.Timestamp.now().strftime("%Y-%m-%d"),
                              n=len(m["sns"]), variant=s["variant"], case=args.case, k=s["k"],
                              a=s["a"], t0=tau[0], t1=tau[-1], rev=rev,
                              path=args.path_in_include or d, trest0=trest0, trest1=300.0,
                              lines="\n".join(lines)))
    print(f"{len(m['sns'])} SED en {d}; include {include}")
    cols = ["M4400_peak", "M5500_peak", "M6400_peak", "c4400_6400_at_peak", "s_rise", "s_dec"]
    if args.rise == "powerlaw":
        cols += ["tau_m", "tau_exp", "t_exp_phys"]
        print(f"subida: {int(params['rise_fallback'].sum())} con fallback "
              f"(tau_m - tau_exp mediana {dt_med:.2f} d); GENRANGE_TREST desde {trest0:g}")
        if args.explosion:
            print(f"explosión: {params['rise_source'].value_counts().to_dict()}; c = {c_rise:.2f}, "
                  f"tau_exp sin fecha = {tau_exp_calib:.2f}")
    print(params[cols].describe(percentiles=[0.16, 0.5, 0.84]).round(2).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
