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
    if not z["good"].all():
        raise ValueError("el template tiene píxeles sin soporte; falta rellenarlos antes de exportar")
    return {"W": W, "H": H, "sns": z["sns"].astype(str), "t_grid": z["t_grid"],
            "wave": z["wave"], "stretch": z["stretch"], "groups": z["groups"].astype(str),
            "chi2_obj": z["chi2_obj"], "summary": summary}


def reconstruct(m, i):
    """L_ν [erg/s/Hz] del objeto i en (λ de la grilla, τ)."""
    return (m["W"][i] @ m["H"]).reshape(m["wave"].size, m["t_grid"].size) * L_UNIT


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

    def __init__(self, v19_dir, lam, edges, smooth_aa=100.0, edge_trim=150.0):
        with open(os.path.join(v19_dir, "NON1A.LIST")) as f:
            self.files = [ln.split()[3] for ln in f
                          if ln.startswith("NON1A:") and ln.split()[2] == "Ic-BL"]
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


# ------------------------------------------------------------------------------------ SED
def sed_object(lnu, wave, tau, s_r, s_d, lam, extend=None):
    """(fase física, F_λ a 10 pc en `lam`). `lnu` en (wave, τ); `extend(phases)` devuelve la
    forma fuera de [wave[0], wave[-1]] (ver `V19Shape`); sin `extend`, flujo 0 fuera."""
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
    flam = out * C_AA / lam[None, :] ** 2 / FOUR_PI_D2
    return phase, flam


def write_sed(path, phase, lam, flam, header):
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
    ap.add_argument("--lam-min", type=float, default=1700.0)
    ap.add_argument("--lam-max", type=float, default=11000.0)
    ap.add_argument("--dlam", type=float, default=10.0)
    ap.add_argument("--extend", choices=["v19", "none"], default="v19")
    ap.add_argument("--v19-dir", default=V19_DIR)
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
        extend = V19Shape(args.v19_dir, lam, (float(wave[0]), float(wave[-1])))

    d = os.path.join(os.path.abspath(args.out), f"NON1ASED.{args.name}")
    os.makedirs(d, exist_ok=True)
    rev = _git_rev()
    rows, lines, listing = [], [], []
    wgt = 1.0 / len(m["sns"])
    for i, sn in enumerate(m["sns"]):
        s_r, s_d = (float(x) for x in m["stretch"][i])
        phase, flam = sed_object(reconstruct(m, i), wave, tau, s_r, s_d, lam, extend)
        fn = f"nmf_{sn}.SED"
        write_sed(os.path.join(d, fn + ".gz"), phase, lam, flam,
                  [f"{fn}: reconstruccion NMF (k = {s['k']}) de {sn}; F_lambda [erg/s/cm2/A] a 10 pc",
                   f"fase en reposo desde el maximo pseudo-bolometrico; s_sub {s_r:.3f}, "
                   f"s_caida {s_d:.3f}; {args.name}, commit {rev}"])
        idx = args.index0 + i
        listing.append(f"NON1A:  {idx}  Ic-BL  {fn}")
        lines.append(f"NON1A:          {idx}  {wgt:.6f}    0.00      0.00    {args.sntype}  "
                     f"## Ic-BL    {sn}")
        mB, mV, mR = (abs_mag(flam, lam, a) for a in (4400.0, 5500.0, 6400.0))
        j = int(np.argmin(mV))
        rows.append({"index": idx, "sn": sn, "group": m["groups"][i], "s_rise": s_r,
                     "s_dec": s_d, "chi2_obj": float(m["chi2_obj"][i]),
                     "M4400_peak": float(mB.min()), "M5500_peak": float(mV[j]),
                     "M6400_peak": float(mR.min()), "phase_M5500_peak": float(phase[j]),
                     "c4400_6400_at_peak": float(mB[j] - mR[j]),
                     **{f"W{c + 1}": float(w) for c, w in enumerate(m["W"][i])}})
    with open(os.path.join(d, "NON1A.LIST"), "w", encoding="utf-8") as f:
        f.write(f"# {args.name}: template NMF de Ic-BL (ALCeS); ver DOCUMENTATION.README\n")
        f.write("\n".join(listing) + "\n")
    params = pd.DataFrame(rows)
    params.to_csv(os.path.join(d, "params.csv"), index=False, float_format="%.5g")
    np.savez_compressed(os.path.join(d, "components.npz"), H=m["H"], W=m["W"], sns=m["sns"],
                        wave=wave, tau=tau, stretch=m["stretch"])
    trest0 = float(np.floor(tau[0] * params["s_rise"].max()))
    ext_txt = ("forma media de las Ic-BL de V19 empalmada en el borde (provisorio)" if extend
               else "sin flujo")
    with open(os.path.join(d, "DOCUMENTATION.README"), "w", encoding="utf-8") as f:
        f.write(f"""DOCUMENTATION:
  PURPOSE: template NMF de SN Ic-BL para simulacion (ALCeS, research/templates_nmf)
  REF:
  - AUTHOR: ALCeS (borrador interno, sin publicar)
  NOTES:
  - Un SED por objeto de entrenamiento ({len(m['sns'])}): reconstruccion W_i H del NMF
    (k = {s['k']}, alpha = {s['a']}, variante {s['variant']}, caso {args.case}) en tau entre
    {tau[0]:g} y {tau[-1]:g} d, vuelta al tiempo fisico con los estiramientos del objeto.
  - F_lambda en erg/s/cm2/A a 10 pc; fase en reposo desde el maximo pseudo-bolometrico.
  - Corregido por la Via Lactea; NO corregido por el host (no sumar extincion del host).
  - lambda del template: {wave[0]:.0f}-{wave[-1]:.0f} A; fuera de ese rango: {ext_txt}.
  - Dentro del rango el SED es suave (sin lineas): sirve para fotometria de banda ancha.
  - Muestra limitada en magnitud: funcion de luminosidad sesgada a objetos brillantes.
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
    print(params[["M4400_peak", "M5500_peak", "M6400_peak", "c4400_6400_at_peak", "s_rise",
                  "s_dec"]].describe().round(2).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
