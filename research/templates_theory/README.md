# Templates NMF sobre grillas teóricas

Línea pedida por el profesor (2026-11-13): para las clases con pocos datos observados, el NMF se
hace sobre grillas de modelos teóricos. **Es un trabajo separado** de `research/templates_nmf`
(observacional): otro directorio, otras salidas y otro informe, para poder mostrar los dos sin
confundirlos. Este directorio puede reusar el código de `templates_nmf` (por ejemplo `nmf/wnmf.py`),
importándolo, pero no escribe nada allí, y `templates_nmf` no lee nada de aquí.

## Qué clases

Las que tienen menos de unos 15 objetos en el nivel `modelo` de
`research/templates_nmf/catalog/viability.md` (2026-11-13):

| Clase | `modelo` observacional | Grillas teóricas ya inventariadas |
|---|---|---|
| Icn | 0 | ninguna |
| Ibn | 2 | ninguna |
| Ca-rich | 1 | ninguna |
| SLSN-II | 1 | ninguna |
| PISN | 0 (sin detecciones confirmadas) | `kasen11_pisn_models`, `kozyreva_pisn_stella_garching` (ya en ALCeS) |
| Iax | 18 (al límite) | `hesma_models` (a pedido) |

Las grillas de Ia, II e Ib/Ic que ya están en el catálogo (`dessart*`, `moriya23_stella_rsg_grid`,
`goldstein_kasen18_grid`, `shen18_subch_detonations`) quedan como comparación, no como prioridad:
esas clases tienen datos observados.

## Pasos

1. **Inventario:** buscar grillas para Icn, Ibn, Ca-rich y SLSN-II con el agente 1
   (`templates_nmf/agents/template-scout.md`, `kind=model_grid`), en partes propias
   (`research/templates_theory/catalog/parts/theory_<clase>.csv`, validadas con
   `templates_nmf/catalog/validate_catalog.py` hacia `templates_theory/catalog/sources.csv`).
   En curso (2026-11-13).
2. **Formato común:** cada grilla pasa a SED L_λ(t, λ) en reposo, o a curvas de luz
   sintéticas en la misma grilla ln λ × t que el NMF observacional, para comparar componentes.
3. **NMF:** sobre los modelos, sin GP (los modelos no tienen ruido ni huecos). Pesos uniformes, o
   según la incertidumbre del modelo si la grilla la publica.
4. **Muestreo:** los coeficientes W de cada modelo definen la distribución de la que se sortean
   objetos nuevos para SNANA, igual que en el trabajo observacional.

## Accesos
- HESMA: modelos de explosiones termonucleares (Ia, Iax, otras Ia), a pedido. Solo sirve aquí, para
  Iax y otras Ia con pocos datos; no tiene Ic-BL ni clases de interacción.
