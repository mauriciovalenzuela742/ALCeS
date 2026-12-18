# Eficiencia con incertidumbre Eficiencia WFD: r8u frente a r9

modelo  n_sed  n_gen  n_det  eficiencia_% wilson95_%  sed_boot_sd_% sed_boot95_%  max_frac_det_1_sed  n_sed_50%_det
   r8u    118 200000   3735        1.8675  1.81–1.93       0.205900    1.52–2.32            0.020348             44
    r9    118 200000   4195        2.0975  2.04–2.16       0.263241    1.66–2.69            0.053635             39
   r9m    118 200000   3750        1.8750  1.82–1.94       0.207002    1.52–2.33            0.020533             44
  r9lo    118 200000   4915        2.4575  2.39–2.53       0.337454    1.90–3.21            0.069583             31
  r9hi    118 200000   3882        1.9410  1.88–2.00       0.221017    1.57–2.43            0.025760             42

## Diferencia contra r8u (bootstrap de SED independiente)

modelo ref  dif_%    boot95_%  P(dif>0)
    r9 r8u 0.2300 0.06 a 0.49    1.0000
   r9m r8u 0.0075 0.00 a 0.01    0.9956
  r9lo r8u 0.5900 0.24 a 1.07    1.0000
  r9hi r8u 0.0735 0.01 a 0.16    0.9990
