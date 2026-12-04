"""Imágenes GP de curvas de luz en la grilla ln λ × t (en reposo), para el NMF.

Decisión del profesor (2026-11-12): la matriz V del NMF y sus pesos se definen sobre ln λ × t, no
sobre banda × bin de fase. Cada SN se ajusta con un GP 2D de `gpimg` (Matérn-3/2 en t × SE en
ln λ; F. Förster) y su posterior se evalúa en una grilla común.

- Tiempo en reposo: t = (MJD − t0) / (1 + z). λ en reposo: λ_eff / (1 + z).
- El GP se ajusta en f_nu observado [µJy]; la imagen se pasa a L_nu multiplicando por
  `distances.lnu_factor(mu, z)` (constante por objeto).
- gpimg admite 6 longitudes de onda por curva (`MAXB`). Si un objeto tiene más bandas, se quedan
  6 elegidas para cubrir λ (las extremas y luego las más separadas en ln λ; `select_bands`) y se
  informa cuáles se descartaron (no se fusionan bandas distintas).
- Jitter: se ajusta con y sin un término de ruido blanco extra y se usa el jitter solo si baja el
  -log L en más de 1 (criterio de Akaike con un parámetro más).

Pesos para W·H (`pixel_weights`):
- w = 1/var del posterior, y w = 0 en píxeles lejos de los datos: a más de `radius` longitudes
  de escala, combinando t y ln λ, del dato más cercano. Ahí el GP vuelve a su media previa (0) y
  el NMF no debe aprender esa media.
- Los píxeles vecinos del posterior están correlacionados. Para no contar varias veces la misma
  información, w se divide por el número de píxeles por longitud de escala en cada eje
  (aproximación; la covarianza completa no entra en el NMF con pesos diagonales).

Las funciones que no ajustan (máscara, pesos, selección de bandas) no importan gpimg, así que se
pueden probar sin compilarlo.
"""
from dataclasses import dataclass, field

import numpy as np

MAXB = 6  # GPIMG_MAXB de gpimg 0.2.0
JITTER_DNLL = 1.0


def select_bands(band, maxb=MAXB, lam=None, min_pts=3):
    """(máscara de puntos a usar, bandas descartadas). Con más de `maxb` bandas:
    - sin `lam`: quedan las de más puntos (empate: orden alfabético);
    - con `lam` (λ por punto; 2026-12-02, rango 1600–11 000 Å): se prioriza cubrir λ. Entre las
      bandas con ≥ `min_pts` puntos se toman la más azul y la más roja y luego, una a una, la que
      está más lejos en ln λ de las ya elegidas (empate: más puntos). Si no alcanzan, se completa
      por número de puntos. Así no se pierden las bandas UV y NIR, que suelen tener pocos puntos."""
    band = np.asarray(band).astype(str)
    names, counts = np.unique(band, return_counts=True)
    if names.size <= maxb:
        return np.ones(band.size, bool), []
    if lam is None:
        order = sorted(zip(-counts, names))
        keep = [n for _, n in order[:maxb]]
        return np.isin(band, keep), sorted(set(names) - set(keep))
    lam = np.asarray(lam, float)
    lnl = {n: float(np.log(np.median(lam[band == n]))) for n in names}
    cnt = dict(zip(names, counts))
    cand = [n for n in names if cnt[n] >= min_pts]
    keep = []
    if cand:
        keep = [min(cand, key=lambda n: lnl[n])]
        reddest = max(cand, key=lambda n: lnl[n])
        if reddest not in keep and maxb > 1:
            keep.append(reddest)
        while len(keep) < maxb and len(keep) < len(cand):
            rest = [n for n in cand if n not in keep]
            keep.append(max(rest, key=lambda n: (min(abs(lnl[n] - lnl[k]) for k in keep),
                                                 cnt[n])))
    if len(keep) < maxb:
        rest = sorted((-cnt[n], n) for n in names if n not in keep)
        keep += [n for _, n in rest[:maxb - len(keep)]]
    return np.isin(band, keep), sorted(set(names) - set(keep))


@dataclass
class ObjectGP:
    """GP ajustado de un objeto, con los datos en reposo."""
    sn: str
    z: float
    t0: float                      # MJD de referencia del eje t
    t: np.ndarray                  # días en reposo desde t0
    band: np.ndarray
    lnw: np.ndarray                # ln λ en reposo de cada punto
    waves: dict                    # {banda: λ en reposo [Å]}
    gp: object = None
    theta: np.ndarray = None
    jitter: bool = False
    nll: float = np.nan
    converged: bool = False
    dropped_bands: list = field(default_factory=list)
    flux: np.ndarray = None        # f_nu [µJy] de cada punto (para validar contra los datos)
    err: np.ndarray = None
    origin: np.ndarray = None      # "phot" o "spec" (fotometría sintética) de cada punto

    @property
    def length_time(self):
        return float(np.exp(self.theta[1]))

    @property
    def length_wave(self):
        return float(np.exp(self.theta[2]))


def fit_object(sn, mjd, band, lam_obs, flux, err, z, t0=None, maxb=MAXB, jitter="auto",
               origin=None, min_lt=None, min_lw=None):
    """Ajusta el GP de un objeto. `lam_obs` es la λ_eff del filtro de cada punto (sistema del
    observador); por banda se usa su mediana. `origin` ("phot"/"spec" por punto) solo se guarda,
    para validar después contra la fotometría real. `min_lt` [d] y `min_lw` [ln λ] (2026-12-04):
    cotas inferiores de las escalas; sin ellas una escala puede caer al límite de gpimg y dejar las
    bandas o las épocas desconectadas."""
    import gpimg

    mjd, flux, err = (np.asarray(x, float) for x in (mjd, flux, err))
    band = np.asarray(band).astype(str)
    lam_obs = np.asarray(lam_obs, float)
    origin = (np.full(mjd.size, "phot") if origin is None else np.asarray(origin).astype(str))
    ok = np.isfinite(mjd) & np.isfinite(flux) & np.isfinite(err) & (err > 0) & np.isfinite(lam_obs)
    mjd, band, lam_obs, flux, err, origin = (x[ok] for x in (mjd, band, lam_obs, flux, err, origin))
    keep, dropped = select_bands(band, maxb, lam_obs)
    mjd, band, lam_obs, flux, err, origin = (x[keep] for x in (mjd, band, lam_obs, flux, err,
                                                                 origin))
    if t0 is None:
        t0 = float(np.median(mjd))
    t = (mjd - t0) / (1.0 + z)
    waves = {b: float(np.median(lam_obs[band == b])) / (1.0 + z) for b in np.unique(band)}
    gp = gpimg.GP(t, band, flux, err, wavelengths=waves)
    def fit_bounds(jit):
        if min_lt is None and min_lw is None:
            return {}
        lo, hi = np.array(gpimg.default_bounds(gp.flux, gp.flux_err, jit), float).T
        for i, m in ((1, min_lt), (2, min_lw)):
            if m is not None:
                lo[i] = max(lo[i], np.log(m))
        th0 = np.clip(gpimg.default_theta0(gp.flux, gp.flux_err, jit), lo, hi)
        return {"bounds": list(zip(lo, hi)), "theta0": th0}

    r0 = gp.fit(**fit_bounds(False))
    th, nll, use_j, conv = gp.theta.copy(), r0.nll, False, r0.converged
    if jitter in ("auto", True):
        r1 = gp.fit(jitter=True, **fit_bounds(True))
        if jitter is True or r0.nll - r1.nll > JITTER_DNLL:
            th, nll, use_j, conv = gp.theta.copy(), r1.nll, True, r1.converged
        gp.theta = th
    lnw = np.log(np.array([waves[b] for b in band]))
    return ObjectGP(sn, float(z), t0, t, band, lnw, waves, gp, th, use_j, float(nll), conv,
                    dropped, flux, err, origin)


def support_mask(t_data, lnw_data, t_grid, lnw_grid, lt, llam, radius=1.0, shift=0.0,
                 max_dlnw=None):
    """Máscara (n_λ, n_t): True donde algún dato está a <= `radius` longitudes de escala.
    `shift` (escalar o uno por fila de λ) es el corrimiento de la grilla: el píxel (j, i) está en
    t = t_grid[i] + shift[j].
    `max_dlnw` (2026-12-02): además, solo cuentan los datos a <= `max_dlnw` en ln λ de la fila.
    Con la longitud de escala en λ típica (0.44 en ln λ) el radio de una longitud de escala aceptaba
    filas a un factor 1.55 en λ del dato más cercano, que son extrapolación del GP (prueba de
    1600–11 000 Å); con `max_dlnw` ≈ 0.1–0.15 el NMF solo ve píxeles cerca de los datos en λ."""
    t_data, lnw_data = np.asarray(t_data, float), np.asarray(lnw_data, float)
    t_grid, lnw_grid = np.asarray(t_grid, float), np.asarray(lnw_grid, float)
    shift = np.broadcast_to(np.asarray(shift, float), lnw_grid.shape)
    out = np.zeros((lnw_grid.size, t_grid.size), bool)
    if t_data.size == 0:
        return out
    for j, lw in enumerate(lnw_grid):
        near = np.ones(lnw_data.size, bool) if max_dlnw is None else \
            np.abs(lnw_data - lw) <= max_dlnw
        if not near.any():
            continue
        dl = ((lnw_data[near] - lw) / llam) ** 2                    # (n_near,)
        dt = ((t_grid[None, :] + shift[j] - t_data[near][:, None]) / lt) ** 2
        out[j] = (dt + dl[:, None]).min(axis=0) <= radius ** 2
    return out


def correlation_factor(lt, llam, dt_grid, dlnw_grid):
    """Píxeles por longitud de escala (al menos 1 por eje)."""
    return max(1.0, lt / dt_grid) * max(1.0, llam / dlnw_grid)


def pixel_weights(var, mask, ncorr=1.0, var_floor=0.0):
    """w = 1/var / ncorr dentro de la máscara; 0 fuera o con varianza no positiva."""
    var = np.asarray(var, float) + var_floor
    w = np.zeros_like(var)
    good = mask & np.isfinite(var) & (var > 0)
    w[good] = 1.0 / var[good] / ncorr
    return w


def predict_image(obj, t_grid, wave_grid, shift=0.0):
    """Media y varianza del posterior (n_λ, n_t) en f_nu [µJy], con la grilla de tiempo corrida en
    `shift` días (escalar, o uno por fila de λ para la alineación por λ)."""
    t_grid = np.asarray(t_grid, float)
    wave_grid = np.asarray(wave_grid, float)
    if np.ndim(shift) == 0:
        p = obj.gp.predict(t_grid + float(shift), wave_grid, smoother="rts")
        return p.mean, p.var
    mean = np.empty((wave_grid.size, t_grid.size))
    var = np.empty_like(mean)
    for j, w in enumerate(wave_grid):
        p = obj.gp.predict(t_grid + float(shift[j]), [w], smoother="rts")
        mean[j], var[j] = p.mean[0], p.var[0]
    return mean, var
