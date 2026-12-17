# Bandas DECam griz (DES-SN)

Copiadas el 2026-12-17 desde `$SNDATA_ROOT/filters/DES/DES-SN3YR_DECam/` del cluster (NLHPC, SNANA 11.05p).

- Origen: Burke et al. 2018 (calibración FGCM; ADS 2018AJ....155...41B), funciones de transmisión Y3A2, versión de E. Rykoff y J. Lasker (2018).
- Incluyen la atmósfera a una masa de aire de 1.3. Son las que usó el análisis cosmológico DES-SN3YR (ver `DOCUMENTATION.README`).
- Formato: λ [Å] y transmisión, en dos columnas. Se leen con `nmf/synphot_filters.read_filter`.
- Uso: prueba de colores de DES (tarea T2 del plan `plan-para-dos-tareas-frolicking-ember`).
