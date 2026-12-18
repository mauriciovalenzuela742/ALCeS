# Eficiencia con incertidumbre Eficiencia DDF: r8u frente a r9

modelo  n_sed  n_gen  n_det  eficiencia_% wilson95_%  sed_boot_sd_% sed_boot95_%  max_frac_det_1_sed  n_sed_50%_det
   r8u    118  20000    832         4.160  3.89–4.45       0.441490    3.40–5.16            0.021635             38
    r9    118  20000   1018         5.090  4.79–5.40       0.660194    3.99–6.55            0.069745             33
   r9m    118  20000    834         4.170  3.90–4.46       0.443561    3.40–5.18            0.021583             38
  r9lo    118  20000   1341         6.705  6.37–7.06       1.127716    4.87–9.22            0.132737             22
  r9hi    118  20000    925         4.625  4.34–4.92       0.561800    3.68–5.85            0.062703             34

## Diferencia contra r8u (bootstrap de SED independiente)

modelo ref  dif_%    boot95_%  P(dif>0)
    r9 r8u  0.930 0.35 a 1.76    1.0000
   r9m r8u  0.010 0.00 a 0.03    0.8660
  r9lo r8u  2.545 1.00 a 4.81    1.0000
  r9hi r8u  0.465 0.11 a 1.02    0.9998
