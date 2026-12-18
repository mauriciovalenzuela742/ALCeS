# Propuesta de texto: UV calibrado (r9) en el artículo de Ic-BL

Estado: **borrador para revisión. No está aplicado** en `main.tex` ni en `main_es.tex`.

- Las cifras salen de `uv/icbl_uv_validation_hst.md`, `uv/icbl_uv_calib_hst_eps.json` y `uv/r9_compare/r9_compare.md`.
- Cada bloque dice dónde va y qué reemplaza.
- La versión en español para `main_es.tex` se escribe cuando el texto en inglés quede aprobado.

**Decisión de fondo que te toca:**
- **Opción A:** r9e pasa a ser la biblioteca principal del artículo y r8u queda como la variante "UV empírico".
- **Opción B (la propuesta):** r8u sigue como principal y r9e entra solo en la sección de LSST y en la discusión. Es menos invasiva: no cambia las pruebas de BTS ni el resto, que no dependen del UV.

El texto de abajo está escrito para **B**. Al final se indica qué cambia con A.

---

## 1. §2.x Templates for simulation (`sec:templates`)

**Dónde va:** después de "...Section~\ref{sec:lsst} shows why this choice matters for LSST." (fin del párrafo del UV).

**Qué hace:** agrega un párrafo nuevo.

```latex
We also built a calibrated version of the library, r9, that keeps the templates above
3300~\AA\ and replaces the empirical ultraviolet with a physical shape calibrated on data. The shape
is the mean of the CMFGEN helium-star models he9--he12 of \citet{Dessart2020}, the most energetic of
that grid, joined to each template at 3300~\AA. Below 3300~\AA\ it is tilted by
$\Delta m(\lambda,t) = [c_0 + c_1 t + \varepsilon]\,x(\lambda)$, with
$x(\lambda) = \ln(3300/\lambda)/\ln(3300/2600)$, so that $\Delta m$ is the change at 2600~\AA\ and
vanishes at 3300~\AA. We fit $c_0$, $c_1$ and the intrinsic scatter of $\varepsilon$ to the
ultraviolet data of 11 \icbl: \textit{Swift}/UVOT photometry \citep{Brown2014}, SDSS $u'$ of
SN~2005kr, and HST spectra of SN~2002ap and SN~2014ad \citep{Kwok2022} integrated in boxes of
200~\AA. Each ultraviolet point is compared with the same-night $B$ and $V$, with the reddening
term removed so that host extinction does not enter. Non-detections enter as limits in a censored
likelihood \citep{Tobin1958}, each object carries equal weight, and the uncertainties come from a
bootstrap over objects. The fit gives $c_0 = -1.06 \pm 0.55$~mag (brighter than the CMFGEN shape),
$c_1 = +0.053 \pm 0.030$~mag~d$^{-1}$ and $\sigma_{\rm int} = 1.75 \pm 0.28$~mag; $t$ is the
rest-frame phase, restricted to $[-10, 30]$~d, and the tilt is held constant below 2000~\AA, where no
\icbl\ has data. Each template receives the $\varepsilon$ of one of the 11 objects, drawn at random
and estimated as that object's posterior mean (range $-2.2$ to $+1.7$~mag, standard deviation
1.1~mag), so that the library reproduces the observed ultraviolet diversity without extrapolating a
Gaussian tail. Leaving one object out, the calibration predicts the ultraviolet of each object with a
median error of 1.37~mag, no better than the empirical shape (1.38~mag): with 11 objects the
ultraviolet of a single \icbl\ remains unpredictable at the 1~mag level, and the calibration
constrains only the population.
```

**Nota:** el LOO no mejora con HST: 1.37 frente a 1.38. Solo con Swift y SDSS, sin HST, mejoraba a 1.18. Lo escribí tal cual. Si prefieres no destacarlo, se puede quitar la última oración.

---

## 2. §4.x Detection efficiencies (`sec:lsst`)

**Dónde va:** al final del párrafo que termina en "...which only a larger sample of early ultraviolet observations can reduce."

**Qué hace:** reemplaza esa última oración por:

```latex
Calibrating the ultraviolet on the 11 \icbl\ that have data (library r9,
Section~\ref{sec:templates}) gives $1.93\%$ (1.57--2.41\%) in WFD and $4.43\%$ (3.59--5.54\%) in
DDF, and moving $c_0$ by $\pm1\sigma$ gives 1.89--2.08\% and 4.25--4.88\%, within the uncertainty
of the library. Its mean calibration alone, without the per-object $\varepsilon$, is
indistinguishable from the empirical ultraviolet (1.88\% and 4.17\%); the change comes from the
ultraviolet diversity, which lets the templates with the brightest ultraviolet be detected farther
away. The fraction of WFD detections at $z>0.6$ rises from 0.10 to 0.12 (0.24 against 0.19 in DDF).
Drawing $\varepsilon$ from a Gaussian with the fitted $\sigma_{\rm int}$ instead of from the
observed objects gives $2.10\%$ and $5.09\%$ and concentrates the detections in a few extreme
templates, so the shape of the ultraviolet distribution, not only its width, matters for LSST.
The prediction is therefore limited by the number of \icbl\ with early ultraviolet data.
```

**Filas nuevas en `tab:eff`,** después de la fila `NMF, $1/V_{\rm max}$`:

```latex
NMF r9, calibrated ultraviolet & 118 & 1.93 [1.57, 2.41] & 4.43 [3.59, 5.54] & 43 \\
NMF r9, $c_0\pm1\sigma$ & 118 & 1.89--2.08 & 4.25--4.88 & 40--44 \\
```

**Agregado a `\tablecomments`:**

```latex
r9 rows: ultraviolet below 3300~\AA\ calibrated on 11 \icbl\ (Section~\ref{sec:templates}).
```

**Nota:** `tab:nz` no existe en `main.tex`. Si la quieres, la armo con `uv/r9_compare/nz_*.csv`.

---

## 3. §5 Discussion, "What the tests constrain"

**Qué hace:** reemplaza desde "The three objects with photometry below 3300~\AA, ..." hasta "...the most direct way to reduce this uncertainty." por:

```latex
Eleven \icbl\ have ultraviolet photometry or spectra, and calibrating the ultraviolet on them
(Section~\ref{sec:templates}) changes the LSST efficiency by only $+0.07$ percentage points in WFD
and $+0.27$ in DDF, within the template-library uncertainty. The calibration does not, however, make
the ultraviolet of a single object predictable: the scatter between objects is 1.1--1.7~mag at
2600~\AA, the objects seem to fall in two groups (SN~2002ap, SN~2014ad and SN~2020adow faint;
SN~2006aj, SN~2016coi and SN~2018gep bright) that their optical color does not separate, and no
\icbl\ has data below 2000~\AA, which the $u$ band samples at $z \gtrsim 0.8$. Early \textit{Swift}
and, in the future, \textit{ULTRASAT} \citep{Shvartzvald2024} observations of \icbl\
\citep{Brown2014} remain the most direct way to reduce this uncertainty.
```

**Además:** en el párrafo "Redshift estimation", "the ultraviolet matters only at $z>0.6$, about 10\% of the detections" pasa a ser "**10--12\%**".

---

## 4. Bibliografía nueva (`refs.bib`), por verificar en ADS antes de aplicar

- **Dessart2020:** Dessart, L., Yoon, S.-C., Livneh, R., Langer, N., Hillier, D. J. 2020, A&A, 642, A106. *Supernovae Ib and Ic from the explosion of helium stars*.
- **Tobin1958:** Tobin, J. 1958, Econometrica, 26, 24. *Estimation of relationships for limited dependent variables*.

---

## Si se elige la opción A (r9e como principal)

- **Resumen y conclusiones:** las eficiencias pasan de 1.87 % a 1.93 % en WFD y de 4.16 % a 4.43 % en DDF.
- **Sección BTS:** no debería cambiar, porque a z < 0.1 las bandas g y r no ven bajo 3300 Å. Hay que verificarlo con una corrida de `bts_sim` con r9e antes de afirmarlo.
- **Release:** el artículo citaría `templates-nmf-icbl-r9` en vez de r8u.
- **Regresor de z:** habría que volver a correrlo con r9e.
