"""NMF de curvas de luz sobre imágenes GP (ln λ × t): grilla de configuraciones.

Uso (en NLHPC, con gpimg instalado; ver ../requirements.txt):
    python run_grid.py [--classes snii sesn icbl] [--variants bol band perlambda] [--cases A B]

Decisiones del profesor (2026-11-12) que implementa:
- NMF sobre curvas de luz; V y los pesos de W·H en la grilla ln λ × t en reposo (`gpgrid`).
- Luminosidad, no solo forma: L_nu con la distancia de `assemble/distances.py` (flujo de Hubble
  para z_CMB >= 0.01, independiente debajo). Sin distancia, el objeto queda fuera.
- Sin corrección por extinción del host.
- Alineación por la luminosidad máxima, con tres variantes (`peak.py`): bol, band, perlambda.
- Objetos con fotometría o espectros: caso A suma la fotometría sintética de los espectros
  (`assemble/spec_synphot.py`); caso B usa solo fotometría.

Por cada clase × variante × caso escribe `out/grid/<clase>/<variante>_<caso>/` con `nmf.npz`,
`summary.json` y `components.png`, y por clase `objects.csv` (un renglón por objeto y caso: GP,
máximos y en qué configuraciones entró). `compare_grid.py` arma la tabla comparativa.

Elección de k y alpha: la misma regla que `explore_csp_snii_phot.py` (menor χ² medio de la
validación cruzada; con empate dentro de la dispersión entre pliegues, el k más chico).
"""
import argparse
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ASSEMBLE = os.path.join(HERE, "..", "assemble")
sys.path.insert(0, HERE)
sys.path.insert(0, ASSEMBLE)
import gpgrid  # noqa: E402
import peak as peakmod  # noqa: E402
import photcv  # noqa: E402
import wnmf  # noqa: E402
from distances import lnu_factor  # noqa: E402

# Tablas de entrada; TEMPLATES_NMF_IN apunta a una copia congelada (p. ej. el holdout, 2026-12-06,
# mientras otra cadena reescribe assemble/out).
OUT = os.environ.get("TEMPLATES_NMF_IN", os.path.join(ASSEMBLE, "out"))
L_UNIT = 1e27            # L_nu en unidades de 1e27 erg/s/Hz
ERR_FLOOR_MAG = 0.03     # piso de calibración fotométrica, en cuadratura
# Rango del template (2026-12-02: toda la investigación en 1600–11 000 Å en reposo). Entran las
# bandas con λ en reposo dentro del rango ampliado en 0.1 en ln λ (≈ 1450–12 150 Å), que todavía
# informan los bordes; antes se cortaba en 10 000 Å observados y el NIR quedaba fuera.
WAVE_RANGE = (1600.0, 11000.0)
REST_MARGIN = 0.1
REST_CUT = (WAVE_RANGE[0] * math.exp(-REST_MARGIN), WAVE_RANGE[1] * math.exp(REST_MARGIN))
N_WAVE = 38              # mismo paso en ln λ (≈ 0.052) que la grilla vieja de 20 filas en 3300–8800
MIN_POINTS = 10          # puntos por objeto para ajustar el GP
MIN_CELLS = 30           # píxeles con peso por objeto
MIN_OBJ = 8              # objetos con peso por píxel
SESN_TYPES = ["IIb", "Ib", "Ic", "Ic-BL"]
UVOT_BANDS = ("uvotuvw2", "uvotuvm2", "uvotuvw1", "uvotu")
FORCED_WINDOW = (-30.0, 200.0)   # días (observador) desde la primera detección, como las alertas
# UV temprano que no es de la SN: 2006aj (GRB 060218, MJD 53784.149), ruptura y enfriamiento hasta
# ~3 d; con esos 160 puntos de UVOT la escala temporal del GP caía a 0.5 d (2026-12-04).
UV_FROM_MJD = {"2006aj": 53787.15}


def bad_atlas(forced, alerts, nsig=5.0, dt=1.5, frac=0.15, ratio=0.9, n_drop=3):
    """Máscara de puntos de ATLAS a descartar (2026-12-04): ATLAS o contra ZTF r de alertas a ≤ `dt`
    días, |F_o − ratio·F_r| > nsig · hypot(σ_o, frac·F_r). Un objeto con ≥ `n_drop` puntos malos
    pierde la banda o (línea base o referencia mal restada; SN 2025svz tenía −1450 µJy)."""
    bad = np.zeros(len(forced), bool)
    r = {sn: g.sort_values("mjd") for sn, g in alerts[alerts["band"] == "ztfr"].groupby("sn")}
    sn, band = forced["sn"].to_numpy(), forced["band"].to_numpy()
    mjd, f, e = (forced[c].to_numpy(float) for c in ("mjd", "fnu_ujy", "err"))
    for i in np.flatnonzero(band == "atlaso"):
        if sn[i] not in r:
            continue
        g = r[sn[i]]
        j = int(np.argmin(np.abs(g["mjd"].to_numpy() - mjd[i])))
        if abs(g["mjd"].to_numpy()[j] - mjd[i]) > dt:
            continue
        fr = float(g["fnu_ujy"].to_numpy()[j])
        bad[i] = abs(f[i] - ratio * fr) > nsig * np.hypot(e[i], frac * fr)
    for s in np.unique(sn[bad]):
        if bad[sn == s].sum() >= n_drop:
            bad |= (sn == s) & (band == "atlaso")
    return bad


# ------------------------------------------------------------------------------------ datos
def _phot(path, survey, sample_name, extra=None):
    d = pd.read_csv(path, dtype={"sn": str})
    if "in_sample" in d:
        d = d[d["in_sample"]]
    d = d[d["fnu_ujy"].notna() & d["fnu_err_ujy"].notna()
          & d["lambda_rest"].between(*REST_CUT)]
    floor = d["fnu_ujy"].abs() * ERR_FLOOR_MAG * math.log(10) / 2.5
    d = d.assign(err=np.hypot(d["fnu_err_ujy"], floor), origin="phot", survey=survey,
                 sample=sample_name)
    if extra is not None:
        d = d.assign(**extra)
    cols = ["sn", "mjd", "band", "lambda_eff", "fnu_ujy", "err", "origin", "survey", "sample"]
    return d[cols + [c for c in ("type",) if c in d]]


def load_class(cls, case, exclude=(), use_forced=True, clean_atlas=False, cut_uv=False,
               use_osc=False):
    """Tabla larga de puntos (fotometría y, en el caso A, sintética) de una clase."""
    if cls == "snii":
        ph = _phot(os.path.join(OUT, "csp_snii", "photometry.csv"), "CSP", "csp_snii",
                   {"type": "II"})
        if case == "A":
            sp = pd.read_csv(os.path.join(OUT, "csp_snii", "synphot.csv"), dtype={"sn": str})
            sp = sp.assign(err=sp["fnu_err_ujy"], survey="CSP", sample="csp_snii", type="II")
            ph = pd.concat([ph, sp[ph.columns]], ignore_index=True)
    elif cls == "sesn":
        if case == "A":
            raise NotImplementedError(
                "caso A de despojadas: falta armar los espectros de CfA (Modjaz+14)")
        csp = _phot(os.path.join(OUT, "csp_sesn", "photometry.csv"), "CSP", "csp_sesn")
        cfa = _phot(os.path.join(OUT, "cfa_sesn", "photometry.csv"), "CfA", "cfa_sesn")
        cfa = cfa[~cfa["sn"].isin(csp["sn"])]  # en las SN comunes se usa CSP-I
        ph = pd.concat([csp, cfa], ignore_index=True)
        ph = ph[ph["type"].isin(SESN_TYPES)]
    elif cls == "icbl":
        # Clase prioritaria (2026-11-13). ZTF BTS (g, r de las alertas, `build_ztf_icbl.py`) más
        # las Ic-BL de CSP-I y CfA. No hay SN en común: CSP/CfA son anteriores a 2010 y ZTF, de 2018.
        ztf = _phot(os.path.join(OUT, "ztf_icbl", "photometry.csv"), "ZTF", "ztf_icbl")
        forced = os.path.join(OUT, "ztf_icbl", "photometry_forced.csv")
        if os.path.exists(forced) and use_forced:
            # Fotometría forzada (ATLAS c/o y, cuando llegue, ZTF FPS g/r; `forced_phot.py`).
            # Por (SN, banda): la forzada reemplaza a las alertas solo en las bandas que tiene, así
            # que hoy ATLAS se suma a g/r de alertas (2026-12-02; antes reemplazaba la SN entera).
            # Misma ventana que las alertas (`build_ztf_icbl.py`), desde la primera detección:
            # sin ella entraban ~600 d de línea base y t0 = mediana(MJD) se corría.
            fp = _phot(forced, "ZTF", "ztf_icbl")
            first = pd.read_csv(os.path.join(OUT, "ztf_icbl", "sample.csv"),
                                dtype={"sn": str}).set_index("sn")["first_det_mjd"]
            dt = fp["mjd"] - fp["sn"].map(first)
            fp = fp[(dt >= FORCED_WINDOW[0]) & (dt <= FORCED_WINDOW[1])]
            if clean_atlas:
                bad = bad_atlas(fp, ztf)
                print(f"ATLAS descartado: {bad.sum()} puntos; "
                      f"{fp[bad].groupby('sn').size().to_dict()}", flush=True)
                fp = fp[~bad]
            have = set(zip(fp["sn"], fp["band"]))
            keep = [(s, b) not in have for s, b in zip(ztf["sn"], ztf["band"])]
            ztf = pd.concat([fp, ztf[keep]], ignore_index=True)
        csp = _phot(os.path.join(OUT, "csp_sesn", "photometry.csv"), "CSP", "csp_sesn")
        cfa = _phot(os.path.join(OUT, "cfa_sesn", "photometry.csv"), "CfA", "cfa_sesn")
        cfa = cfa[~cfa["sn"].isin(csp["sn"])]
        old = pd.concat([csp, cfa], ignore_index=True)
        parts = [ztf, old[old["type"] == "Ic-BL"]]
        ptf = os.path.join(OUT, "ptf_icbl", "photometry.csv")
        if os.path.exists(ptf):
            # (i)PTF de Taddia+19 (`build_ptf_icbl.py`): Bgriz con resta de template, 2009-2017;
            # sin SN en común con ZTF (2018-) ni con CSP/CfA (hasta 2009).
            parts.append(_phot(ptf, "PTF", "ptf_icbl"))
        osc = os.path.join(OUT, "osc_icbl", "photometry.csv")
        if use_osc and os.path.exists(osc):
            # Ic-BL del censo con fotometría publicada en OSC (`build_osc_icbl.py`, 2026-12-04).
            parts.append(_phot(osc, "OSC", "osc_icbl"))
        ph = pd.concat(parts, ignore_index=True)
        sousa = os.path.join(OUT, "sousa_icbl", "photometry.csv")
        if os.path.exists(sousa):
            # UV de Swift/UVOT (SOUSA, `build_sousa_icbl.py`; 2026-12-02, rango 1600–11 000 Å):
            # solo UVW2, UVM2, UVW1 y U; B y V de UVOT repetirían bandas ópticas. Cada punto se
            # asigna a la muestra y survey de su SN, para que el GP lo ajuste junto al resto.
            uv = _phot(sousa, "Swift", "sousa_icbl")
            uv = uv[uv["band"].isin(UVOT_BANDS)]
            key = ph.drop_duplicates("sn").set_index("sn")
            uv = uv[uv["sn"].isin(key.index)]
            if cut_uv:
                uv = uv[uv["mjd"] >= uv["sn"].map(UV_FROM_MJD).fillna(-np.inf)]
            uv = uv.assign(survey=uv["sn"].map(key["survey"]), sample=uv["sn"].map(key["sample"]))
            ph = pd.concat([ph, uv[ph.columns]], ignore_index=True)
        if case == "A":
            # Espectros de WISeREP como fotometría sintética escalada a la fotometría de su época
            # (`assemble/build_wiserep_icbl.py`): colores en bandas nuevas (U, i, z) y relleno
            # de huecos en t.
            sp = pd.read_csv(os.path.join(OUT, "icbl_spec", "synphot.csv"), dtype={"sn": str})
            key = ph.drop_duplicates("sn").set_index("sn")
            sp = sp[sp["sn"].isin(key.index)]
            sp = sp.assign(err=sp["fnu_err_ujy"], survey=sp["sn"].map(key["survey"]),
                           sample=sp["sn"].map(key["sample"]), type="Ic-BL")
            ph = pd.concat([ph, sp[ph.columns]], ignore_index=True)
    else:
        raise ValueError(cls)
    return ph[~ph["sn"].isin(exclude)]


def load_distances():
    d = pd.read_csv(os.path.join(OUT, "distances.csv"), dtype={"sn": str})
    return {(r["sample"], r["sn"]): r for _, r in d.iterrows()}


# ------------------------------------------------------------------------------------ objetos
def process_objects(ph, dist, grid, args):
    """Ajusta el GP de cada objeto y busca sus máximos. Devuelve (objetos, tabla)."""
    t_grid, wave = grid
    objs, rows = [], []
    for sn, g in ph.groupby("sn", sort=True):
        sample = g["sample"].iloc[0]
        row = {"sn": sn, "sample": sample, "survey": g["survey"].iloc[0],
               "type": g["type"].iloc[0] if "type" in g else "",
               "n_points": len(g), "n_spec_points": int((g["origin"] == "spec").sum()),
               "bands": ";".join(sorted(g["band"].unique())), "status": ""}
        dr = dist.get((sample, sn))
        if dr is None or dr["dist_status"] != "ok":
            row["status"] = "sin_distancia"
            rows.append(row)
            continue
        if len(g) < MIN_POINTS:
            row["status"] = "pocos_puntos"
            rows.append(row)
            continue
        z, mu = float(dr["z_helio"]), float(dr["mu"])
        obj = gpgrid.fit_object(sn, g["mjd"], g["band"], g["lambda_eff"], g["fnu_ujy"], g["err"], z,
                                origin=g["origin"], min_lt=args.min_lt, min_lw=args.min_lw)
        lt, ll = obj.length_time, obj.length_wave
        row.update(z=z, mu=mu, dist_method=dr["dist_method"], t0_mjd=obj.t0, l_time=lt, l_wave=ll,
                   jitter=obj.jitter, nll=obj.nll, converged=obj.converged,
                   dropped_bands=";".join(obj.dropped_bands))
        # Imagen fina solo dentro del rango con datos, para buscar el máximo sin extrapolar.
        tf = np.arange(obj.t.min(), obj.t.max() + 1e-9, args.dt_peak)
        if tf.size < 3:
            row["status"] = "rango_corto"
            rows.append(row)
            continue
        mean, var = gpgrid.predict_image(obj, tf, wave)
        pk = peakmod.find_peaks(tf, wave, mean, var, obj.t, obj.lnw, window=lt, llam=ll,
                                bol_range=args.peak_range)
        for v in ("bol", "band"):
            row[f"t_peak_{v}"], row[f"t_peak_err_{v}"], row[f"why_{v}"] = pk[v]
        row["t_rise_half"], row["t_dec_half"] = pk["bol_width"]
        tps, _, why = pk["perlambda"]
        row["perlambda_rows_ok"] = int(sum(w == "" for w in why))
        obj.factor = float(lnu_factor(mu, z)) / L_UNIT
        obj.peaks = pk
        objs.append(obj)
        rows.append(row)
    return objs, pd.DataFrame(rows)


def aligned(obj, variant, grid, args):
    """(media, peso, puntos) de la imagen alineada en L_nu [1e27 erg/s/Hz], o None si no hay
    máximo. `puntos` son los datos observados en las mismas unidades y con el tiempo alineado, para
    la validación de `photcv`."""
    t_grid, wave = grid
    lnw = np.log(wave)
    lt, ll = obj.length_time, obj.length_wave
    # Estiramiento del tiempo: la imagen usa τ = (t − t_peak) / s, con s = s_r antes del máximo y
    # s = s_d después (`peak.stretch_time`). Sin estiramiento, s_r = s_d = 1.
    s_r = s_d = 1.0
    if variant in peakmod.STRETCH_VARIANTS:
        tp, _, why = obj.peaks["bol"]
        if why:
            return None
        rows_ok, shift = np.ones(wave.size, bool), float(tp)
        s_d = float(getattr(obj, "stretch", 1.0))
        s_r = float(getattr(obj, "stretch_rise", 1.0)) if variant == "bolstretch2" else s_d
    elif variant == "perlambda":
        tps, _, why = obj.peaks["perlambda"]
        rows_ok = np.array([w == "" for w in why])
        if rows_ok.sum() < 2:
            return None
        shift = np.where(rows_ok, tps, 0.0)
    else:
        tp, _, why = obj.peaks[variant]
        if why:
            return None
        rows_ok, shift = np.ones(wave.size, bool), float(tp)
    t_phys = peakmod.stretch_time(t_grid, s_r, s_d)
    mean, var = gpgrid.predict_image(obj, t_phys, wave, shift)
    mask = gpgrid.support_mask(obj.t, obj.lnw, t_phys, lnw, lt, ll, args.radius, shift,
                               getattr(args, "max_dlnw", None))
    mask &= rows_ok[:, None]
    # Píxeles correlacionados: con dos estiramientos el paso en t físico cambia en el máximo; se
    # usa la media geométrica (aproximación; solo escala los pesos de todo el objeto).
    ncorr = gpgrid.correlation_factor(lt, ll, args.dt * np.sqrt(s_r * s_d),
                                      float(np.mean(np.diff(lnw))))
    f = obj.factor
    w = gpgrid.pixel_weights(var * f ** 2, mask, ncorr)
    m = mean * f
    s = 1.0
    if args.normalize == "peak":
        s = np.nanmax(np.where(mask, m, np.nan))
        if not np.isfinite(s) or s <= 0:
            return None
        m, w = m / s, w * s ** 2
    pts = None
    if obj.flux is not None:
        # Solo la fotometría observada: los puntos sintéticos de espectros (caso A) tienen un piso
        # de calibración propio y harían que el χ² de A y B no fuera comparable.
        ph = (obj.origin == "phot") if obj.origin is not None else np.ones(obj.t.size, bool)
        t_al = peakmod.unstretch_time(photcv.aligned_times(obj.t, obj.lnw, shift, lnw, rows_ok),
                                      s_r, s_d)
        if ph.any():
            pts = {"t": t_al[ph], "lnw": obj.lnw[ph], "band": obj.band[ph],
                   "y": obj.flux[ph] * f / s, "err": obj.err[ph] * f / s}
    return m, w, pts


# ------------------------------------------------------------------------------------ NMF
def object_weights(groups, mode="none", cap=5.0):
    """Factor por objeto que multiplica sus pesos en el NMF.
    - "none": 1.
    - "bands" (2026-11-25): cada grupo de `photcv.band_groups` pesa lo mismo en total
      (n / (n_grupos · n_grupo)), normalizado a media 1 y con el cociente entre grupos limitado a
      `cap`, para que dos o tres objetos no dominen H."""
    groups = np.asarray(groups)
    w = np.ones(groups.size)
    if mode == "none" or np.unique(groups).size < 2:
        return w
    if mode != "bands":
        raise ValueError(mode)
    labels, counts = np.unique(groups, return_counts=True)
    raw = {g: groups.size / (labels.size * c) for g, c in zip(labels, counts)}
    lo = min(raw.values())
    raw = {g: min(v, lo * cap) for g, v in raw.items()}
    for g, v in raw.items():
        w[groups == g] = v
    return w / w.mean()


def stretch_factors(widths, lo=0.5, hi=2.0):
    """s = ancho / mediana de los anchos medidos, acotado a [lo, hi]; 1 si no hay ancho.
    Devuelve (s, referencia)."""
    widths = np.asarray(widths, float)
    ok = np.isfinite(widths) & (widths > 0)
    if not ok.any():
        return np.ones(widths.size), np.nan
    ref = float(np.median(widths[ok]))
    s = np.ones(widths.size)
    s[ok] = np.clip(widths[ok] / ref, lo, hi)
    return s, ref


def set_stretch(objs, rise=False, lim=(0.5, 2.0)):
    """Fija `obj.stretch` (caída, t₊½) y, con `rise`, `obj.stretch_rise` (subida, t₋½) del
    pseudo-bolométrico, en los objetos con máximo `bol` válido. Sin ancho medido, s = 1 (la mediana
    de la población). Devuelve un resumen para `summary.json`."""
    valid = [o for o in objs if not o.peaks["bol"][2]]
    info = {"n_valid": len(valid)}
    for side, idx, attr in (("dec", 1, "stretch"), ("rise", 0, "stretch_rise")):
        if side == "rise" and not rise:
            continue
        w = np.array([o.peaks["bol_width"][idx] for o in valid], float)
        s, ref = stretch_factors(w, *lim)
        for o, si in zip(valid, s):
            setattr(o, attr, float(si))
        n_meas = int(np.isfinite(w).sum())
        info.update({f"t_{side}_half_ref": ref, f"n_{side}_measured": n_meas})
        print(f"    estiramiento ({side}): t½ de referencia {ref:.1f} d; medido en {n_meas} de "
              f"{len(valid)}; s en [{s.min():.2f}, {s.max():.2f}]", flush=True)
    return info


def choose(cv):
    best_a, best = min(cv, key=lambda ak: cv[ak][0])
    for k in range(1, best):
        if (best_a, k) not in cv:
            continue
        if cv[(best_a, k)][0] - cv[(best_a, best)][0] <= cv[(best_a, best)][1]:
            return best_a, k
    return best_a, best


def run_config(objs, variant, grid, args, out):
    t_grid, wave = grid
    imgs, sns, pts, strs, drop = [], [], [], [], {}
    stretch_info = (set_stretch(objs, rise=(variant == "bolstretch2"), lim=args.stretch_lim)
                    if variant in peakmod.STRETCH_VARIANTS else None)
    for o in objs:
        r = aligned(o, variant, grid, args)
        if r is None:
            drop["sin_maximo"] = drop.get("sin_maximo", 0) + 1
            continue
        m, w, p = r
        if (w > 0).sum() < MIN_CELLS:
            drop["pocos_pixeles"] = drop.get("pocos_pixeles", 0) + 1
            continue
        imgs.append((m.ravel(), w.ravel()))
        sns.append(o.sn)
        pts.append(p)
        strs.append((float(getattr(o, "stretch_rise", getattr(o, "stretch", 1.0))),
                     float(getattr(o, "stretch", 1.0))) if stretch_info else (1.0, 1.0))
    if len(sns) < 5:
        return {"variant": variant, "n_obj": len(sns), "dropped": drop,
                "error": "menos de 5 objetos"}
    V = np.array([m for m, _ in imgs])
    Wt = np.array([w for _, w in imgs])
    V = np.where(Wt > 0, V, 0.0)
    good = (Wt > 0).sum(0) >= MIN_OBJ
    V, Wt = V[:, good], Wt[:, good]
    cover = float((Wt > 0).mean())
    print(f"  {variant}: {V.shape[0]} objetos x {V.shape[1]} píxeles; cobertura {cover:.0%}",
          flush=True)

    wmed = float(np.median(Wt[Wt > 0]))
    groups = photcv.band_groups(pts)
    obj_w = object_weights(groups, args.obj_weight, args.obj_weight_cap)
    if args.obj_weight != "none":
        # Después de `wmed`, para que el ridge (α · wmed) sea el mismo que sin pesos por objeto.
        Wt = Wt * obj_w[:, None]
        print("    pesos por objeto: " + ", ".join(
            f"{g} ({(groups == g).sum()} obj) × {obj_w[groups == g][0]:.2f}"
            for g in np.unique(groups)), flush=True)
    lnw_grid = np.log(wave)
    shape = (wave.size, t_grid.size)
    cv, cv_groups = {}, {}
    for a in args.alphas:
        for k in range(1, args.kmax + 1):
            if args.cv == "phot":
                # Doble validación contra la fotometría observada (`photcv`): objetos fuera para H,
                # mitad de los puntos para W, la otra mitad para el χ².
                gout = {}
                mean, sd, _, n_eval = photcv.phot_cv(V, Wt, pts, good, shape, lnw_grid, t_grid, k,
                                                     a * wmed, n_folds=args.folds,
                                                     seed=args.cv_seed,
                                                     stat=args.cv_stat, groups=groups,
                                                     group_out=gout)
                cv[(a, k)] = (mean, sd, float(n_eval))
                cv_groups[(a, k)] = {g: (float(np.mean(v)), float(np.std(v)))
                                     for g, v in gout.items()}
                gtxt = "; ".join(f"{g} {m:.2f}" for g, (m, _) in cv_groups[(a, k)].items())
                print(f"    a={a:g} k={k}: χ²/punto de prueba {mean:.2f} ± {sd:.2f} "
                      f"({n_eval} objetos evaluados; {gtxt})", flush=True)
            else:
                mean, folds, med = wnmf.cv_score(V, Wt, k, frac=0.1, n_folds=args.folds,
                                                 n_iter=300, alpha=a * wmed)
                cv[(a, k)] = (mean, float(np.std(folds)), med)
                print(f"    a={a:g} k={k}: χ² por celda oculta {mean:.2f} ± {np.std(folds):.2f} "
                      f"(mediana {med:.2f})", flush=True)
    cv = {key: v for key, v in cv.items() if np.isfinite(v[0])}
    if not cv:
        return {"variant": variant, "n_obj": len(sns), "dropped": drop,
                "error": "validación sin objetos evaluables"}
    best_a, best = choose(cv)
    W, H, hist = wnmf.fit(V, Wt, best, n_iter=1000, tol=1e-8, alpha=best_a * wmed)
    dof = max((Wt > 0).sum() - best * (V.shape[0] + V.shape[1]), 1)
    chi2_red = float(wnmf.chi2(V, Wt, W, H) / dof)
    # χ²/punto de prueba de cada objeto con la H final (no es fuera de muestra para H: es un
    # diagnóstico por objeto para encontrar los mal representados).
    Hf = photcv.full_components(H, good, *shape)
    per_obj = [photcv.score_object(Hf, lnw_grid, t_grid, p) if p is not None else None
               for p in pts]
    chi_obj = np.array([s[0] / s[1] if s else np.nan for s in per_obj])
    obj_group_med = {g: float(np.nanmedian(chi_obj[groups == g]))
                     for g in np.unique(groups) if np.isfinite(chi_obj[groups == g]).any()}

    os.makedirs(out, exist_ok=True)
    np.savez_compressed(os.path.join(out, "nmf.npz"), V=V, weights=Wt, W=W, H=H,
                        sns=np.array(sns), good=good, t_grid=t_grid, wave=wave,
                        chi2_obj=chi_obj, groups=groups, obj_weight=obj_w,
                        stretch=np.array(strs))
    summary = {"variant": variant, "n_obj": len(sns), "n_pix": int(V.shape[1]),
               "coverage": cover, "dropped": drop, "a": best_a, "k": best,
               "chi2_red": chi2_red, "normalize": args.normalize,
               "cv_kind": f"phot-{args.cv_stat}" if args.cv == "phot" else args.cv,
               "obj_weight": args.obj_weight, "t_max": float(t_grid[-1]),
               "stretch": stretch_info,
               "n_obj_group": {g: int((groups == g).sum()) for g in np.unique(groups)},
               "chi2_obj_median": float(np.nanmedian(chi_obj)) if np.isfinite(chi_obj).any()
               else None,
               "chi2_obj_median_group": obj_group_med,
               "cv": [{"a": a, "k": k, "mean": v[0], "std": v[1],
                       ("n_eval" if args.cv == "phot" else "median"): v[2],
                       **({"groups": cv_groups[(a, k)]} if (a, k) in cv_groups else {})}
                      for (a, k), v in cv.items()]}
    with open(os.path.join(out, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    plot(H, good, grid, out, variant)
    return summary


def plot(H, good, grid, out, variant):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t_grid, wave = grid
    k = H.shape[0]
    fig, axes = plt.subplots(1, k, figsize=(3.6 * k, 3.2), squeeze=False)
    for c in range(k):
        img = np.full(good.size, np.nan)
        img[good] = H[c]
        ax = axes[0, c]
        ax.imshow(img.reshape(wave.size, t_grid.size), origin="lower", aspect="auto",
                  extent=[t_grid[0], t_grid[-1], 0, wave.size], cmap="viridis")
        ticks = np.linspace(0, wave.size - 1, 4).astype(int)
        ax.set_yticks(ticks + 0.5, [f"{wave[i]:.0f}" for i in ticks])
        ax.set_title(f"componente {c + 1}")
        ax.set_xlabel("τ = (t − t_max) / s  [d]" if variant in peakmod.STRETCH_VARIANTS
                      else "días desde el máximo (" + variant + ")")
    axes[0, 0].set_ylabel("λ en reposo [Å]")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "components.png"), dpi=120)
    plt.close(fig)


# ------------------------------------------------------------------------------------ main
def build_parser():
    """Opciones de la grilla; `holdout.py` las reutiliza para evaluar con la misma configuración."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--classes", nargs="+", default=["snii", "sesn"])
    ap.add_argument("--variants", nargs="+", default=list(peakmod.VARIANTS))
    ap.add_argument("--cases", nargs="+", default=["B", "A"])
    ap.add_argument("--exclude", nargs="*", default=["2005bf"],
                    help="SN fuera del NMF (2005bf: Ib de doble máximo, ver README)")
    ap.add_argument("--t-min", type=float, default=-30.0)
    ap.add_argument("--t-max", type=float, default=150.0)
    ap.add_argument("--dt", type=float, default=3.0)
    ap.add_argument("--dt-peak", type=float, default=0.5)
    ap.add_argument("--wave-min", type=float, default=WAVE_RANGE[0])
    ap.add_argument("--wave-max", type=float, default=WAVE_RANGE[1])
    ap.add_argument("--n-wave", type=int, default=N_WAVE)
    ap.add_argument("--radius", type=float, default=1.0)
    ap.add_argument("--max-dlnw", type=float, default=None,
                    help="máscara de soporte: solo datos a <= esto en ln λ de la fila (2026-12-02)")
    ap.add_argument("--no-forced", action="store_true",
                    help="no usar photometry_forced.csv (solo alertas en ZTF), como hasta 2026-12-01")
    ap.add_argument("--min-lt", type=float, default=None, help="escala temporal mínima del GP [d]")
    ap.add_argument("--min-lw", type=float, default=None, help="escala mínima del GP en ln λ")
    ap.add_argument("--peak-range", type=float, nargs=2, default=None,
                    help="λ en reposo del pseudo-bolométrico que fija máximo y anchos [Å]")
    ap.add_argument("--stretch-lim", type=float, nargs=2, default=(0.5, 2.0),
                    help="cotas del estiramiento por objeto")
    ap.add_argument("--clean-atlas", action="store_true", help="ver bad_atlas (2026-12-04)")
    ap.add_argument("--osc", action="store_true", help="sumar las Ic-BL de build_osc_icbl.py")
    ap.add_argument("--cut-uv", action="store_true", help="aplicar UV_FROM_MJD (2026-12-04)")
    ap.add_argument("--normalize", choices=["none", "peak"], default="none")
    ap.add_argument("--kmax", type=int, default=6)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--cv", choices=["phot", "cells"], default="phot",
                    help="phot: doble validación contra la fotometría (photcv, 2026-11-14); "
                         "cells: celdas ocultas de la imagen GP (la de antes, χ² ≈ 0)")
    ap.add_argument("--cv-seed", type=int, default=0,
                    help="semilla de la partición en pliegues y del inicio del NMF en la validación")
    ap.add_argument("--cv-stat", choices=["median", "group", "pooled"], default="median",
                    help="resumen por pliegue de la validación phot; group: mediana por grupo de "
                         "bandas (pocas/multi) y promedio entre grupos (2026-11-25)")
    ap.add_argument("--obj-weight", choices=["none", "bands"], default="none",
                    help="bands: los objetos multibanda (≥3) y los de pocas bandas pesan lo mismo "
                         "en total en el NMF (2026-11-25)")
    ap.add_argument("--obj-weight-cap", type=float, default=5.0)
    ap.add_argument("--alphas", type=float, nargs="+", default=[0.01, 0.1])
    ap.add_argument("--out", default=os.path.join(HERE, "out", "grid"))
    return ap


def make_grid(args):
    return (np.arange(args.t_min, args.t_max + 1e-9, args.dt),
            np.geomspace(args.wave_min, args.wave_max, args.n_wave))


def main(argv=None):
    args = build_parser().parse_args(argv)

    grid = (np.arange(args.t_min, args.t_max + 1e-9, args.dt),
            np.geomspace(args.wave_min, args.wave_max, args.n_wave))
    dist = load_distances()
    for cls in args.classes:
        tables = []
        for case in args.cases:
            try:
                ph = load_class(cls, case, args.exclude, use_forced=not args.no_forced,
                                clean_atlas=args.clean_atlas, cut_uv=args.cut_uv, use_osc=args.osc)
            except NotImplementedError as e:
                print(f"{cls} caso {case}: omitido ({e})")
                continue
            print(f"{cls} caso {case}: {ph['sn'].nunique()} objetos, {len(ph)} puntos", flush=True)
            objs, table = process_objects(ph, dist, grid, args)
            table["case"] = case
            for variant in args.variants:
                out = os.path.join(args.out, cls, f"{variant}_{case}")
                s = run_config(objs, variant, grid, args, out)
                ok = set(np.load(os.path.join(out, "nmf.npz"))["sns"]) if "k" in s else set()
                table[f"in_{variant}"] = table["sn"].isin(ok)
            tables.append(table)
        if tables:
            os.makedirs(os.path.join(args.out, cls), exist_ok=True)
            pd.concat(tables, ignore_index=True).to_csv(
                os.path.join(args.out, cls, "objects.csv"), index=False, float_format="%.6g")
    return 0


if __name__ == "__main__":
    sys.exit(main())
