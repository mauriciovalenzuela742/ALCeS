# r8u frente a r9 en LSST (plan UV, A6)

## WFD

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


### N(z) de las detectadas (WFD)

modelo  n_det  z_med  z_p16  z_p84  f_z>0.3  f_z>0.6
   r8u   3735  0.357  0.208  0.545    0.631    0.098
    r9   4195  0.384  0.218  0.630    0.671    0.185
   r9m   3750  0.358  0.209  0.547    0.632    0.099
  r9lo   4915  0.431  0.232  0.879    0.719    0.299
  r9hi   3882  0.366  0.213  0.566    0.644    0.126

### u − g en el pico de las detectadas, por z (WFD)

modelo   r8u    r9  r9m  r9lo  r9hi
z                                  
0.0–0.2 1.00  0.92 0.96  0.83  1.01
0.2–0.4 1.47  1.08 1.17  0.79  1.38
0.4–0.6 2.43  2.28 2.76  1.65  2.82
0.6–0.8 2.63  1.16 2.46 -0.30  2.49
0.8–1.2 2.30 -1.72 2.10 -2.14 -1.15

## DDF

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


### N(z) de las detectadas (DDF)

modelo  n_det  z_med  z_p16  z_p84  f_z>0.3  f_z>0.6
   r8u    832  0.426  0.252  0.625    0.761    0.185
    r9   1018  0.471  0.275  0.820    0.802    0.317
   r9m    834  0.426  0.253  0.635    0.761    0.187
  r9lo   1341  0.568  0.308  1.045    0.849    0.472
  r9hi    925  0.447  0.261  0.717    0.782    0.256

### u − g en el pico de las detectadas, por z (DDF)

modelo   r8u    r9  r9m  r9lo  r9hi
z                                  
0.0–0.2 0.95  0.74 0.89  0.68  0.88
0.2–0.4 1.48  0.99 1.17  0.69  1.35
0.4–0.6 2.38  2.49 2.73  1.81  2.96
0.6–0.8 2.57  1.32 2.42 -0.66  2.76
0.8–1.2 2.27 -1.75 2.06 -2.28 -1.21

