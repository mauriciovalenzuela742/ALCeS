"""Validación cruzada doble contra la fotometría observada (2026-11-14).

Por qué: la validación por celdas de la imagen GP (`wnmf.cv_score`) dio χ² ≈ 0 en todas las
configuraciones (pesos 1/var del GP divididos por los píxeles correlacionados), así que no sirve para
elegir k ni para comparar alineaciones. Esta validación no depende de esos pesos:

1. Los objetos se reparten en pliegues. H se ajusta con el NMF de las imágenes de los objetos de
   entrenamiento (como siempre).
2. Para cada objeto de validación, sus puntos fotométricos reales (L_nu y error en las mismas unidades
   que V) se dividen en dos mitades alternadas en el tiempo dentro de cada banda. W del objeto se
   ajusta (NNLS con peso 1/σ²) con una mitad, interpolando H en la posición (ln λ, t alineado) de cada
   punto; el χ² se mide en la otra mitad.
3. Métrica: χ² por punto de la mitad de prueba, sumado sobre los objetos de cada pliegue. Con errores
   bien calibrados, un modelo adecuado da ≈ 1; con k de más, W sobreajusta la mitad de ajuste y el χ²
   de prueba sube.

La alineación se aplica a los puntos igual que a la imagen: t_alineado = t − corrimiento (un escalar,
o en `perlambda` el corrimiento de la fila de λ, interpolado en ln λ entre las filas válidas).
"""
import numpy as np

import wnmf


def full_components(H, good, n_wave, n_t):
    """H (k × píxeles buenos) → (k, n_λ, n_t) con NaN fuera de `good`."""
    out = np.full((H.shape[0], good.size), np.nan)
    out[:, good] = H
    return out.reshape(H.shape[0], n_wave, n_t)


def interp_components(Hf, lnw_grid, t_grid, lnw_pts, t_pts):
    """Interpolación bilineal de cada componente en los puntos. Devuelve (A, válido) con A de
    (n_pts, k); un punto es válido si cae dentro de la grilla y sus 4 vecinos son finitos."""
    lnw_pts, t_pts = np.asarray(lnw_pts, float), np.asarray(t_pts, float)
    k = Hf.shape[0]
    n = lnw_pts.size
    A = np.zeros((n, k))
    inside = ((lnw_pts >= lnw_grid[0]) & (lnw_pts <= lnw_grid[-1]) &
              (t_pts >= t_grid[0]) & (t_pts <= t_grid[-1]))
    j = np.clip(np.searchsorted(lnw_grid, lnw_pts) - 1, 0, lnw_grid.size - 2)
    i = np.clip(np.searchsorted(t_grid, t_pts) - 1, 0, t_grid.size - 2)
    fy = (lnw_pts - lnw_grid[j]) / (lnw_grid[j + 1] - lnw_grid[j])
    fx = (t_pts - t_grid[i]) / (t_grid[i + 1] - t_grid[i])
    c00, c01 = Hf[:, j, i], Hf[:, j, i + 1]
    c10, c11 = Hf[:, j + 1, i], Hf[:, j + 1, i + 1]
    vals = (c00 * (1 - fx) * (1 - fy) + c01 * fx * (1 - fy) +
            c10 * (1 - fx) * fy + c11 * fx * fy)          # (k, n)
    ok = inside & np.all(np.isfinite(vals), axis=0)
    A[ok] = vals[:, ok].T
    return A, ok


def aligned_times(t, lnw, shift, lnw_grid=None, rows_ok=None):
    """t − corrimiento; en `perlambda` (shift por fila) se interpola en ln λ entre filas válidas."""
    if np.ndim(shift) == 0:
        return np.asarray(t, float) - float(shift)
    s = np.interp(lnw, lnw_grid[rows_ok], np.asarray(shift)[rows_ok])
    return np.asarray(t, float) - s


def split_points(t, band):
    """Máscara de la mitad de ajuste: puntos alternados en el tiempo dentro de cada banda."""
    t, band = np.asarray(t, float), np.asarray(band).astype(str)
    fit = np.zeros(t.size, bool)
    for b in np.unique(band):
        idx = np.flatnonzero(band == b)
        idx = idx[np.argsort(t[idx])]
        fit[idx[::2]] = True
    return fit


def score_object(Hf, lnw_grid, t_grid, pts, alpha=0.0, min_fit=3, min_test=3):
    """(χ²_prueba, n_prueba) de un objeto, o None si no hay puntos suficientes.
    `pts`: dict con t (alineado), lnw, band, y (L), err."""
    A, ok = interp_components(Hf, lnw_grid, t_grid, pts["lnw"], pts["t"])
    fit = split_points(pts["t"], pts["band"])
    a, b = ok & fit, ok & ~fit
    if a.sum() < max(min_fit, Hf.shape[0]) or b.sum() < min_test:
        return None
    w = 1.0 / pts["err"] ** 2
    W = wnmf.transform(pts["y"][a][None, :], w[a][None, :], A[a].T, alpha=alpha)[0]
    r = pts["y"][b] - A[b] @ W
    return float(np.sum(w[b] * r ** 2)), int(b.sum())


def object_folds(n, n_folds, seed=0):
    rng = np.random.default_rng(seed)
    return np.array_split(rng.permutation(n), n_folds)


def phot_cv(V, Wt, points, good, shape, lnw_grid, t_grid, k, alpha, n_folds=5, n_iter=300,
            seed=0):
    """χ² por punto de prueba en cada pliegue de objetos. Devuelve (media, sd, por_pliegue,
    n_obj_evaluados). `points[i]` son los puntos del objeto i (ver `score_object`)."""
    n_wave, n_t = shape
    per_fold, n_eval = [], 0
    for test in object_folds(V.shape[0], n_folds, seed):
        train = np.setdiff1d(np.arange(V.shape[0]), test)
        _, H, _ = wnmf.fit(V[train], Wt[train], k, n_iter=n_iter, alpha=alpha, seed=seed)
        Hf = full_components(H, good, n_wave, n_t)
        chi, npts = 0.0, 0
        for i in test:
            s = score_object(Hf, lnw_grid, t_grid, points[i])
            if s is None:
                continue
            chi += s[0]
            npts += s[1]
            n_eval += 1
        if npts:
            per_fold.append(chi / npts)
    per_fold = np.array(per_fold)
    if per_fold.size == 0:
        return np.nan, np.nan, per_fold, 0
    return float(per_fold.mean()), float(per_fold.std()), per_fold, n_eval
