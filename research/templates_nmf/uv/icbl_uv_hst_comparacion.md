# UV de Ic-BL: calibración base frente a la prueba con espectros HST (2026-12-18)

Base: Swift + SDSS (9 objetos). Prueba: base + espectros HST de 2002ap (+0.8 d) y 2014ad (+0.4 y +6.3 d). Misma forma CMFGEN he9–he12, mismo modelo y bootstrap (n = 200).

| Parámetro | Base | Con HST |
|---|---|---|
| c0 (Δm en 2600 Å, t = 0) | -1.78 ± 0.34 | -1.06 ± 0.55 |
| c1 [mag/d] | +0.061 ± 0.018 | +0.053 ± 0.030 |
| σ_int [mag] | 1.21 ± 0.24 | 1.75 ± 0.28 |
| objetos / puntos UV | 9 / 271 | 11 / 292 |

## Validación dejando un objeto fuera (mediana de |residuo|, mag)

| SN | r8u | híbrido base | híbrido con HST |
|---|---|---|---|
| 2002ap | 1.72 | — | 2.31 |
| 2005kr | 0.31 | 0.17 | 0.35 |
| 2006aj | 1.34 | 1.35 | 1.57 |
| 2007D | 0.44 | 0.27 | 1.11 |
| 2007bg | 1.60 | 1.27 | 2.38 |
| 2012ap | 0.21 | 0.22 | 0.63 |
| 2014ad | 0.99 | — | 1.17 |
| 2016coi | 1.42 | 1.09 | 1.86 |
| 2018gep | 3.12 | 3.08 | 4.10 |
| 2020adow | 1.69 | 1.81 | 1.10 |

Mediana entre objetos: r8u 1.38 · híbrido base 1.18 (9 obj.) · híbrido con HST 1.37 (11 obj.).

Lectura: 2002ap y 2014ad (HST) tienen el UV más débil que el relleno de r8u (+1.7 y +1.0 mag) y cerca de la forma CMFGEN de Ic sin calibrar (+0.8 y +0.2); 2006aj, 2018gep y 2016coi lo tienen mucho más brillante. Con HST la dispersión intrínseca sube a ~1.75 mag y el híbrido deja de mejorar a r8u (1.37 frente a 1.38): un desplazamiento común no describe a las Ic-BL; hace falta una variable que separe los dos grupos.
