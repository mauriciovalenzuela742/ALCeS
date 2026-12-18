# Calibración híbrida del UV de Ic-BL (A3–A4, plan UV)

Forma bajo 3300 Å: forma CMFGEN he9+he10+he11+he12 (plan B: Dessart+17 no es público); 11 Ic-BL; término de fase sí.

Modelo: Δm(λ, t) = [c0 + c1·t + ε_obj]·x(λ), x = ln(3300/λ)/ln(3300/2600); Δm > 0 = UV más débil.

- c0 (Δm en 2600 Å a t = 0) = -1.06 ± 0.55 mag
- c1 = +0.053 ± 0.030 mag/d (t acotada a [-10, 30] d)
- σ_int = 1.75 ± 0.28 mag
- 292 puntos UV de 11 objetos (incertidumbres: bootstrap de objetos, n = 200)
- Sin los peculiares (2006aj, 2018gep): c0 = -0.74, c1 = +0.044, σ_int = 1.59 (9 objetos)

## Residuo y por objeto (mediana, sin calibrar; > 0 = UV observado más débil)

      sn  n  r8u (relleno empírico)  CMFGEN he9–he12, sin calibrar
  2002ap  7                    1.72                           0.83
  2005kr  2                   -0.31                          -0.59
  2006aj 10                   -1.34                          -3.10
   2007D  2                    0.44                          -2.07
  2007bg  2                   -1.60                          -3.79
  2012ap  3                    0.21                          -2.03
  2014ad 14                    0.99                           0.15
 2016coi 95                   -0.88                          -2.65
 2018gep 36                   -2.71                          -4.87
2020adow 33                    1.69                          -0.37

## Validación dejando un objeto fuera (detecciones; mediana de |residuo| en mag)

      sn  n  r8u  CMFGEN sin calibrar  híbrido (LOO)
  2002ap  7 1.72                 0.83           2.31
  2005kr  2 0.31                 0.59           0.35
  2006aj 10 1.34                 3.10           1.57
   2007D  2 0.44                 2.07           1.11
  2007bg  2 1.60                 3.79           2.37
  2012ap  3 0.21                 2.03           0.63
  2014ad 14 0.99                 0.96           1.16
 2016coi 95 1.42                 2.65           1.86
 2018gep 36 3.12                 5.27           4.10
2020adow 33 1.69                 1.00           1.10

Mediana entre objetos: r8u 1.38 · CMFGEN sin calibrar 2.05 · híbrido 1.37 mag.
Criterio del plan (A4): el híbrido debe bajar la mediana frente a r8u → CUMPLE.


## Prueba: color B−V en el máximo como covariable

11 objetos con B−V a |fase| ≤ 5 d (mediana 0.32).

- Sin color: c0 = -1.06, c1 = +0.053, σ_int = 1.75
- Con color: c0 = -1.18 ± 0.61, c1 = +0.052, c2 = +1.02 ± 1.59 mag/mag, σ_int = 1.75 ± 0.28

Validación dejando un objeto fuera (mediana de |residuo|, mag):

      sn   B−V  sin color  con color
  2002ap  0.29       2.31       2.42
  2005kr  0.31       0.35       0.32
  2006aj  0.32       1.57       1.65
   2007D  0.21       1.11       0.84
  2007bg  0.99       2.37       3.87
  2012ap  0.89       0.63       1.06
  2014ad  0.53       1.16       1.18
 2016coi  1.04       1.86       4.52
 2018gep -0.21       4.10       4.41
2020adow  0.22       1.10       1.21

Mediana entre objetos: sin color 1.37 · con color 1.43 mag.
