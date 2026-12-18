# Calibración híbrida del UV de Ic-BL (A3–A4, plan UV)

Forma bajo 3300 Å: forma CMFGEN he9+he10+he11+he12 (plan B: Dessart+17 no es público); 9 Ic-BL; término de fase sí.

Modelo: Δm(λ, t) = [c0 + c1·t + ε_obj]·x(λ), x = ln(3300/λ)/ln(3300/2600); Δm > 0 = UV más débil.

- c0 (Δm en 2600 Å a t = 0) = -1.78 ± 0.34 mag
- c1 = +0.061 ± 0.018 mag/d (t acotada a [-10, 30] d)
- σ_int = 1.21 ± 0.24 mag
- 271 puntos UV de 9 objetos (incertidumbres: bootstrap de objetos, n = 200)
- Sin los peculiares (2006aj, 2018gep): c0 = -1.52, c1 = +0.049, σ_int = 0.90 (7 objetos)

## Residuo y por objeto (mediana, sin calibrar; > 0 = UV observado más débil)

      sn  n  r8u (relleno empírico)  CMFGEN he9–he12, sin calibrar
  2005kr  2                   -0.31                          -0.59
  2006aj 10                   -1.34                          -3.10
   2007D  2                    0.44                          -2.07
  2007bg  2                   -1.60                          -3.79
  2012ap  3                    0.21                          -2.03
 2016coi 95                   -0.88                          -2.65
 2018gep 36                   -2.71                          -4.87
2020adow 33                    1.69                          -0.37

## Validación dejando un objeto fuera (detecciones; mediana de |residuo| en mag)

      sn  n  r8u  CMFGEN sin calibrar  híbrido (LOO)
  2005kr  2 0.31                 0.59           0.17
  2006aj 10 1.34                 3.10           1.35
   2007D  2 0.44                 2.07           0.27
  2007bg  2 1.60                 3.79           1.27
  2012ap  3 0.21                 2.03           0.22
 2016coi 95 1.42                 2.65           1.09
 2018gep 36 3.12                 5.27           3.08
2020adow 33 1.69                 1.00           1.81

Mediana entre objetos: r8u 1.38 · CMFGEN sin calibrar 2.36 · híbrido 1.18 mag.
Criterio del plan (A4): el híbrido debe bajar la mediana frente a r8u → CUMPLE.

