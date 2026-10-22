# Fitted F^(n) along q || x (pruned frozen predictors)

Source: `studies/phu/intraband/fit.py` → `results/fit_n<n>.json`. Each term: coefficient (full precision), nearest p/q with q ≤ 48 and its deviation. The stored coefficients are never rounded.

## n0_xx  (3 terms; method discover_formula; validation 1.2e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| dx_epsC*dx_epsC × 1 | 0.9999999999999952 | 1 | -4.8e-15 | 1 | -4.8e-15 |
| dx_epsC*dx_Delta × 1 | -1.999999999999997 | -2 | 3.1e-15 | -2 | 3.1e-15 |
| dx_Delta*dx_Delta × 1 | 0.9999999999999999 | 1 | -1.1e-16 | 1 | -1.1e-16 |

## n0_xy  (4 terms; method discover_formula; validation 2.8e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| dx_epsC*dy_epsC × 1 | 1.0000000000000016 | 1 | 1.6e-15 | 1 | 1.6e-15 |
| dx_epsC*dy_Delta × 1 | -0.9999999999999988 | -1 | 1.2e-15 | -1 | 1.2e-15 |
| dx_Delta*dy_epsC × 1 | -1.0000000000000013 | -1 | -1.3e-15 | -1 | -1.3e-15 |
| dx_Delta*dy_Delta × 1 | 1.0000000000000002 | 1 | 2.2e-16 | 1 | 2.2e-16 |

## n0_yy  (3 terms; method discover_formula; validation 1.3e-14)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| dy_epsC*dy_epsC × 1 | 0.9999999999999751 | 1 | -2.5e-14 | 1 | -2.5e-14 |
| dy_epsC*dy_Delta × 1 | -2.0000000000000058 | -2 | -5.8e-15 | -2 | -5.8e-15 |
| dy_Delta*dy_Delta × 1 | 1.00000000000001 | 1 | 1.0e-14 | 1 | 1.0e-14 |

## n0_xy_im

Identically zero (max |label| / max |F| = 1.4e-16).

## n1_xx  (4 terms; method discover_formula; validation 2.2e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| dx_epsC*dxdx_epsC × 1 | 1.0000000000000067 | 1 | 6.7e-15 | 1 | 6.7e-15 |
| dx_epsC*dxdx_Delta × 1 | -1.0000000000000053 | -1 | -5.3e-15 | -1 | -5.3e-15 |
| dx_Delta*dxdx_epsC × 1 | -1.000000000000001 | -1 | -1.1e-15 | -1 | -1.1e-15 |
| dx_Delta*dxdx_Delta × 1 | 1.0000000000000013 | 1 | 1.3e-15 | 1 | 1.3e-15 |

## n1_xy  (8 terms; method discover_formula; validation 8.4e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| dx_epsC*dxdy_epsC × 1 | 0.4999999999999926 | 1/2 | -7.4e-15 | 1/2 | -7.4e-15 |
| dx_epsC*dxdy_Delta × 1 | -0.4999999999999949 | -1/2 | 5.1e-15 | -1/2 | 5.1e-15 |
| dx_Delta*dxdy_epsC × 1 | -0.4999999999999982 | -1/2 | 1.8e-15 | -1/2 | 1.8e-15 |
| dx_Delta*dxdy_Delta × 1 | 0.49999999999999956 | 1/2 | -4.4e-16 | 1/2 | -4.4e-16 |
| dy_epsC*dxdx_epsC × 1 | 0.49999999999999817 | 1/2 | -1.8e-15 | 1/2 | -1.8e-15 |
| dy_epsC*dxdx_Delta × 1 | -0.5000000000000003 | -1/2 | -3.3e-16 | -1/2 | -3.3e-16 |
| dy_Delta*dxdx_epsC × 1 | -0.5000000000000003 | -1/2 | -3.3e-16 | -1/2 | -3.3e-16 |
| dy_Delta*dxdx_Delta × 1 | 0.5000000000000002 | 1/2 | 2.2e-16 | 1/2 | 2.2e-16 |

## n1_yy  (4 terms; method discover_formula; validation 2.2e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| dy_epsC*dxdy_epsC × 1 | 0.9999999999999967 | 1 | -3.3e-15 | 1 | -3.3e-15 |
| dy_epsC*dxdy_Delta × 1 | -1.000000000000001 | -1 | -1.1e-15 | -1 | -1.1e-15 |
| dy_Delta*dxdy_epsC × 1 | -0.999999999999998 | -1 | 2.0e-15 | -1 | 2.0e-15 |
| dy_Delta*dxdy_Delta × 1 | 1.0000000000000004 | 1 | 4.4e-16 | 1 | 4.4e-16 |

## n1_xy_im  (2 terms; method discover_formula; validation 1.1e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*dx_epsC × Omega_xy | 0.5000000000000006 | 1/2 | 5.6e-16 | 1/2 | 5.6e-16 |
| Delta*dx_Delta × Omega_xy | -0.5000000000000001 | -1/2 | -1.1e-16 | -1/2 | -1.1e-16 |

## n2_xx  (12 terms; method discover_formula; validation 8.7e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*dx_epsC × dx_g_xx | -0.2500000000000127 | -1/4 | -1.3e-14 | -1/4 | -1.3e-14 |
| Delta*dx_Delta × dx_g_xx | 0.25000000000000655 | 1/4 | 6.6e-15 | 1/4 | 6.6e-15 |
| dx_epsC*dx_epsC × g_xx | -1.0000000000000249 | -1 | -2.5e-14 | -1 | -2.5e-14 |
| dx_epsC*dx_Delta × g_xx | 1.4999999999999636 | 3/2 | -3.6e-14 | 3/2 | -3.6e-14 |
| dx_epsC*dxdxdx_epsC × 1 | 0.24999999999999778 | 1/4 | -2.2e-15 | 1/4 | -2.2e-15 |
| dx_epsC*dxdxdx_Delta × 1 | -0.2499999999999992 | -1/4 | 8.0e-16 | -1/4 | 8.0e-16 |
| dx_Delta*dx_Delta × g_xx | -0.4999999999999789 | -1/2 | 2.1e-14 | -1/2 | 2.1e-14 |
| dx_Delta*dxdxdx_epsC × 1 | -0.24999999999999903 | -1/4 | 9.7e-16 | -1/4 | 9.7e-16 |
| dx_Delta*dxdxdx_Delta × 1 | 0.24999999999999953 | 1/4 | -4.7e-16 | 1/4 | -4.7e-16 |
| dxdx_epsC*dxdx_epsC × 1 | 0.25000000000000017 | 1/4 | 1.7e-16 | 1/4 | 1.7e-16 |
| dxdx_epsC*dxdx_Delta × 1 | -0.5 | -1/2 | 0.0e+00 | -1/2 | 0.0e+00 |
| dxdx_Delta*dxdx_Delta × 1 | 0.25000000000000044 | 1/4 | 4.4e-16 | 1/4 | 4.4e-16 |

## n2_xy  (22 terms; method discover_formula; validation 5.5e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*dx_epsC × dx_g_xy | -0.2500000000000003 | -1/4 | -2.8e-16 | -1/4 | -2.8e-16 |
| Delta*dx_epsC × dy_g_xx | 0.1249999999999908 | 1/8 | -9.2e-15 | 1/8 | -9.2e-15 |
| Delta*dx_Delta × dx_g_xy | 0.25000000000000094 | 1/4 | 9.4e-16 | 1/4 | 9.4e-16 |
| Delta*dx_Delta × dy_g_xx | -0.12499999999999684 | -1/8 | 3.2e-15 | -1/8 | 3.2e-15 |
| Delta*dy_epsC × dx_g_xx | -0.12499999999999918 | -1/8 | 8.2e-16 | -1/8 | 8.2e-16 |
| Delta*dy_Delta × dx_g_xx | 0.12499999999999996 | 1/8 | -4.2e-17 | 1/8 | -4.2e-17 |
| dx_epsC*dy_epsC × g_xx | -1.0000000000000036 | -1 | -3.6e-15 | -1 | -3.6e-15 |
| dx_epsC*dy_Delta × g_xx | 0.7500000000000033 | 3/4 | 3.3e-15 | 3/4 | 3.3e-15 |
| dx_epsC*dxdxdy_epsC × 1 | 0.12500000000000205 | 1/8 | 2.1e-15 | 1/8 | 2.1e-15 |
| dx_epsC*dxdxdy_Delta × 1 | -0.1249999999999975 | -1/8 | 2.5e-15 | -1/8 | 2.5e-15 |
| dx_Delta*dy_epsC × g_xx | 0.7500000000000094 | 3/4 | 9.4e-15 | 3/4 | 9.4e-15 |
| dx_Delta*dy_Delta × g_xx | -0.5000000000000056 | -1/2 | -5.6e-15 | -1/2 | -5.6e-15 |
| dx_Delta*dxdxdy_epsC × 1 | -0.1250000000000011 | -1/8 | -1.1e-15 | -1/8 | -1.1e-15 |
| dx_Delta*dxdxdy_Delta × 1 | 0.12499999999999892 | 1/8 | -1.1e-15 | 1/8 | -1.1e-15 |
| dy_epsC*dxdxdx_epsC × 1 | 0.12500000000000044 | 1/8 | 4.4e-16 | 1/8 | 4.4e-16 |
| dy_epsC*dxdxdx_Delta × 1 | -0.12499999999999976 | -1/8 | 2.4e-16 | -1/8 | 2.4e-16 |
| dy_Delta*dxdxdx_epsC × 1 | -0.1250000000000013 | -1/8 | -1.3e-15 | -1/8 | -1.3e-15 |
| dy_Delta*dxdxdx_Delta × 1 | 0.1250000000000003 | 1/8 | 3.1e-16 | 1/8 | 3.1e-16 |
| dxdx_epsC*dxdy_epsC × 1 | 0.250000000000004 | 1/4 | 4.0e-15 | 1/4 | 4.0e-15 |
| dxdx_epsC*dxdy_Delta × 1 | -0.2500000000000018 | -1/4 | -1.8e-15 | -1/4 | -1.8e-15 |
| dxdx_Delta*dxdy_epsC × 1 | -0.25000000000000205 | -1/4 | -2.1e-15 | -1/4 | -2.1e-15 |
| dxdx_Delta*dxdy_Delta × 1 | 0.25000000000000094 | 1/4 | 9.4e-16 | 1/4 | 9.4e-16 |

## n2_yy  (16 terms; method discover_formula; validation 6.0e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*Delta × g_xx*g_yy | 1.0000000000000064 | 1 | 6.4e-15 | 1 | 6.4e-15 |
| Delta*Delta × g_xy*g_xy | -1.0000000000000087 | -1 | -8.7e-15 | -1 | -8.7e-15 |
| Delta*dy_epsC × dx_g_xy | -0.49999999999999833 | -1/2 | 1.7e-15 | -1/2 | 1.7e-15 |
| Delta*dy_epsC × dy_g_xx | 0.24999999999999747 | 1/4 | -2.5e-15 | 1/4 | -2.5e-15 |
| Delta*dy_Delta × dx_g_xy | 0.49999999999999967 | 1/2 | -3.3e-16 | 1/2 | -3.3e-16 |
| Delta*dy_Delta × dy_g_xx | -0.24999999999999906 | -1/4 | 9.4e-16 | -1/4 | 9.4e-16 |
| dy_epsC*dy_epsC × g_xx | -1.000000000000009 | -1 | -9.1e-15 | -1 | -9.1e-15 |
| dy_epsC*dy_Delta × g_xx | 1.500000000000003 | 3/2 | 3.1e-15 | 3/2 | 3.1e-15 |
| dy_epsC*dxdxdy_epsC × 1 | 0.24999999999999925 | 1/4 | -7.5e-16 | 1/4 | -7.5e-16 |
| dy_epsC*dxdxdy_Delta × 1 | -0.2500000000000001 | -1/4 | -1.1e-16 | -1/4 | -1.1e-16 |
| dy_Delta*dy_Delta × g_xx | -0.49999999999999994 | -1/2 | 5.6e-17 | -1/2 | 5.6e-17 |
| dy_Delta*dxdxdy_epsC × 1 | -0.25000000000000083 | -1/4 | -8.3e-16 | -1/4 | -8.3e-16 |
| dy_Delta*dxdxdy_Delta × 1 | 0.2500000000000005 | 1/4 | 5.0e-16 | 1/4 | 5.0e-16 |
| dxdy_epsC*dxdy_epsC × 1 | 0.2500000000000026 | 1/4 | 2.6e-15 | 1/4 | 2.6e-15 |
| dxdy_epsC*dxdy_Delta × 1 | -0.500000000000004 | -1/2 | -4.0e-15 | -1/2 | -4.0e-15 |
| dxdy_Delta*dxdy_Delta × 1 | 0.2500000000000012 | 1/4 | 1.2e-15 | 1/4 | 1.2e-15 |

## n2_xy_im  (6 terms; method discover_formula; validation 2.7e-15)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*dx_epsC × dx_Omega_xy | 0.25000000000000117 | 1/4 | 1.2e-15 | 1/4 | 1.2e-15 |
| Delta*dx_Delta × dx_Omega_xy | -0.25000000000000067 | -1/4 | -6.7e-16 | -1/4 | -6.7e-16 |
| Delta*dxdx_epsC × Omega_xy | 0.2500000000000008 | 1/4 | 7.8e-16 | 1/4 | 7.8e-16 |
| Delta*dxdx_Delta × Omega_xy | -0.2500000000000004 | -1/4 | -3.9e-16 | -1/4 | -3.9e-16 |
| dx_epsC*dx_Delta × Omega_xy | 0.2500000000000009 | 1/4 | 8.9e-16 | 1/4 | 8.9e-16 |
| dx_Delta*dx_Delta × Omega_xy | -0.25000000000000067 | -1/4 | -6.7e-16 | -1/4 | -6.7e-16 |

## n3_xx  (19 terms; method ols_prune; validation 1.3e-14)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*dx_epsC × dxdx_g_xx | -0.12499999999999757 | -1/8 | 2.4e-15 | -1/8 | 2.4e-15 |
| Delta*dx_Delta × dxdx_g_xx | 0.12499999999999999 | 1/8 | -1.4e-17 | 1/8 | -1.4e-17 |
| Delta*dxdx_epsC × dx_g_xx | -0.12499999999999303 | -1/8 | 7.0e-15 | -1/8 | 7.0e-15 |
| Delta*dxdx_Delta × dx_g_xx | 0.12499999999999648 | 1/8 | -3.5e-15 | 1/8 | -3.5e-15 |
| dx_epsC*dx_epsC × dx_g_xx | -0.49999999999999933 | -1/2 | 6.7e-16 | -1/2 | 6.7e-16 |
| dx_epsC*dx_Delta × dx_g_xx | 0.6250000000000083 | 5/8 | 8.3e-15 | 5/8 | 8.3e-15 |
| dx_epsC*dxdx_epsC × g_xx | -1.000000000000023 | -1 | -2.3e-14 | -1 | -2.3e-14 |
| dx_epsC*dxdx_Delta × g_xx | 0.7500000000000019 | 3/4 | 1.9e-15 | 3/4 | 1.9e-15 |
| dx_epsC*dxdxdxdx_epsC × 1 | 0.04166666666666999 | 1/24 | 3.3e-15 | 1/24 | 3.3e-15 |
| dx_epsC*dxdxdxdx_Delta × 1 | -0.04166666666666865 | -1/24 | -2.0e-15 | -1/24 | -2.0e-15 |
| dx_Delta*dx_Delta × dx_g_xx | -0.12500000000000175 | -1/8 | -1.7e-15 | -1/8 | -1.7e-15 |
| dx_Delta*dxdx_epsC × g_xx | 0.7500000000000046 | 3/4 | 4.6e-15 | 3/4 | 4.6e-15 |
| dx_Delta*dxdx_Delta × g_xx | -0.5000000000000029 | -1/2 | -2.9e-15 | -1/2 | -2.9e-15 |
| dx_Delta*dxdxdxdx_epsC × 1 | -0.04166666666666913 | -1/24 | -2.5e-15 | -1/24 | -2.5e-15 |
| dx_Delta*dxdxdxdx_Delta × 1 | 0.04166666666666796 | 1/24 | 1.3e-15 | 1/24 | 1.3e-15 |
| dxdx_epsC*dxdxdx_epsC × 1 | 0.12499999999999457 | 1/8 | -5.4e-15 | 1/8 | -5.4e-15 |
| dxdx_epsC*dxdxdx_Delta × 1 | -0.12499999999999802 | -1/8 | 2.0e-15 | -1/8 | 2.0e-15 |
| dxdx_Delta*dxdxdx_epsC × 1 | -0.12499999999999771 | -1/8 | 2.3e-15 | -1/8 | 2.3e-15 |
| dxdx_Delta*dxdxdx_Delta × 1 | 0.12499999999999925 | 1/8 | -7.5e-16 | 1/8 | -7.5e-16 |

## n3_xy  (44 terms; method ols_prune; validation 5.7e-14)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*dx_epsC × dxdx_g_xy | -0.12499999999999677 | -1/8 | 3.2e-15 | -1/8 | 3.2e-15 |
| Delta*dx_epsC × dxdy_g_xx | 0.062499999999994824 | 1/16 | -5.2e-15 | 1/16 | -5.2e-15 |
| Delta*dx_Delta × dxdx_g_xy | 0.12499999999999667 | 1/8 | -3.3e-15 | 1/8 | -3.3e-15 |
| Delta*dx_Delta × dxdy_g_xx | -0.06249999999999715 | -1/16 | 2.9e-15 | -1/16 | 2.9e-15 |
| Delta*dy_epsC × dxdx_g_xx | -0.06250000000000003 | -1/16 | -2.8e-17 | -1/16 | -2.8e-17 |
| Delta*dy_Delta × dxdx_g_xx | 0.062499999999998945 | 1/16 | -1.1e-15 | 1/16 | -1.1e-15 |
| Delta*dxdx_epsC × dx_g_xy | -0.1250000000000026 | -1/8 | -2.6e-15 | -1/8 | -2.6e-15 |
| Delta*dxdx_epsC × dy_g_xx | 0.06249999999999993 | 1/16 | -6.9e-17 | 1/16 | -6.9e-17 |
| Delta*dxdx_Delta × dx_g_xy | 0.12500000000000214 | 1/8 | 2.1e-15 | 1/8 | 2.1e-15 |
| Delta*dxdx_Delta × dy_g_xx | -0.062499999999999445 | -1/16 | 5.6e-16 | -1/16 | 5.6e-16 |
| Delta*dxdy_epsC × dx_g_xx | -0.062499999999997044 | -1/16 | 3.0e-15 | -1/16 | 3.0e-15 |
| Delta*dxdy_Delta × dx_g_xx | 0.0625 | 1/16 | 0.0e+00 | 1/16 | 0.0e+00 |
| dx_epsC*dx_Delta × dx_g_xy | -0.1249999999999986 | -1/8 | 1.4e-15 | -1/8 | 1.4e-15 |
| dx_epsC*dx_Delta × dy_g_xx | 0.06249999999999696 | 1/16 | -3.0e-15 | 1/16 | -3.0e-15 |
| dx_epsC*dy_epsC × dx_g_xx | -0.5000000000000004 | -1/2 | -4.4e-16 | -1/2 | -4.4e-16 |
| dx_epsC*dy_Delta × dx_g_xx | 0.3750000000000038 | 3/8 | 3.8e-15 | 3/8 | 3.8e-15 |
| dx_epsC*dxdy_epsC × g_xx | -0.49999999999999895 | -1/2 | 1.1e-15 | -1/2 | 1.1e-15 |
| dx_epsC*dxdy_Delta × g_xx | 0.37499999999999445 | 3/8 | -5.6e-15 | 3/8 | -5.6e-15 |
| dx_epsC*dxdxdxdy_epsC × 1 | 0.020833333333342204 | 1/48 | 8.9e-15 | 1/48 | 8.9e-15 |
| dx_epsC*dxdxdxdy_Delta × 1 | -0.020833333333337076 | -1/48 | -3.7e-15 | -1/48 | -3.7e-15 |
| dx_Delta*dx_Delta × dx_g_xy | 0.12499999999999759 | 1/8 | -2.4e-15 | 1/8 | -2.4e-15 |
| dx_Delta*dx_Delta × dy_g_xx | -0.06249999999999991 | -1/16 | 9.0e-17 | -1/16 | 9.0e-17 |
| dx_Delta*dy_epsC × dx_g_xx | 0.31250000000000133 | 5/16 | 1.3e-15 | 5/16 | 1.3e-15 |
| dx_Delta*dy_Delta × dx_g_xx | -0.18750000000000547 | -3/16 | -5.5e-15 | -3/16 | -5.5e-15 |
| dx_Delta*dxdy_epsC × g_xx | 0.37499999999999983 | 3/8 | -1.7e-16 | 3/8 | -1.7e-16 |
| dx_Delta*dxdy_Delta × g_xx | -0.2500000000000008 | -1/4 | -7.8e-16 | -1/4 | -7.8e-16 |
| dx_Delta*dxdxdxdy_epsC × 1 | -0.02083333333333819 | -1/48 | -4.9e-15 | -1/48 | -4.9e-15 |
| dx_Delta*dxdxdxdy_Delta × 1 | 0.020833333333335646 | 1/48 | 2.3e-15 | 1/48 | 2.3e-15 |
| dy_epsC*dxdx_epsC × g_xx | -0.500000000000008 | -1/2 | -8.0e-15 | -1/2 | -8.0e-15 |
| dy_epsC*dxdx_Delta × g_xx | 0.37500000000000405 | 3/8 | 4.1e-15 | 3/8 | 4.1e-15 |
| dy_epsC*dxdxdxdx_epsC × 1 | 0.02083333333333388 | 1/48 | 5.5e-16 | 1/48 | 5.5e-16 |
| dy_epsC*dxdxdxdx_Delta × 1 | -0.020833333333333856 | -1/48 | -5.2e-16 | -1/48 | -5.2e-16 |
| dy_Delta*dxdx_epsC × g_xx | 0.37500000000000144 | 3/8 | 1.4e-15 | 3/8 | 1.4e-15 |
| dy_Delta*dxdx_Delta × g_xx | -0.25000000000000183 | -1/4 | -1.8e-15 | -1/4 | -1.8e-15 |
| dy_Delta*dxdxdxdx_epsC × 1 | -0.02083333333333374 | -1/48 | -4.1e-16 | -1/48 | -4.1e-16 |
| dy_Delta*dxdxdxdx_Delta × 1 | 0.020833333333333634 | 1/48 | 3.0e-16 | 1/48 | 3.0e-16 |
| dxdx_epsC*dxdxdy_epsC × 1 | 0.06250000000000057 | 1/16 | 5.7e-16 | 1/16 | 5.7e-16 |
| dxdx_epsC*dxdxdy_Delta × 1 | -0.062499999999999986 | -1/16 | 1.4e-17 | -1/16 | 1.4e-17 |
| dxdx_Delta*dxdxdy_epsC × 1 | -0.06250000000000042 | -1/16 | -4.2e-16 | -1/16 | -4.2e-16 |
| dxdx_Delta*dxdxdy_Delta × 1 | 0.062499999999999785 | 1/16 | -2.2e-16 | 1/16 | -2.2e-16 |
| dxdy_epsC*dxdxdx_epsC × 1 | 0.06249999999999714 | 1/16 | -2.9e-15 | 1/16 | -2.9e-15 |
| dxdy_epsC*dxdxdx_Delta × 1 | -0.062499999999998626 | -1/16 | 1.4e-15 | -1/16 | 1.4e-15 |
| dxdy_Delta*dxdxdx_epsC × 1 | -0.06249999999999848 | -1/16 | 1.5e-15 | -1/16 | 1.5e-15 |
| dxdy_Delta*dxdxdx_Delta × 1 | 0.06249999999999936 | 1/16 | -6.4e-16 | 1/16 | -6.4e-16 |

## n3_yy  (32 terms; method ols_prune; validation 1.2e-13)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*Delta × g_xx*dx_g_yy | 0.5000000000000111 | 1/2 | 1.1e-14 | 1/2 | 1.1e-14 |
| Delta*Delta × g_xy*dx_g_xy | -1.0000000000000353 | -1 | -3.5e-14 | -1 | -3.5e-14 |
| Delta*Delta × g_yy*dx_g_xx | 0.5000000000000077 | 1/2 | 7.7e-15 | 1/2 | 7.7e-15 |
| Delta*dx_Delta × g_xx*g_yy | 1.0000000000000768 | 1 | 7.7e-14 | 1 | 7.7e-14 |
| Delta*dx_Delta × g_xy*g_xy | -1.0000000000001552 | -1 | -1.6e-13 | -1 | -1.6e-13 |
| Delta*dy_epsC × dxdx_g_xy | -0.25000000000000366 | -1/4 | -3.7e-15 | -1/4 | -3.7e-15 |
| Delta*dy_epsC × dxdy_g_xx | 0.12500000000001935 | 1/8 | 1.9e-14 | 1/8 | 1.9e-14 |
| Delta*dy_Delta × dxdx_g_xy | 0.25000000000000083 | 1/4 | 8.3e-16 | 1/4 | 8.3e-16 |
| Delta*dy_Delta × dxdy_g_xx | -0.12500000000000763 | -1/8 | -7.6e-15 | -1/8 | -7.6e-15 |
| Delta*dxdy_epsC × dx_g_xy | -0.2500000000000052 | -1/4 | -5.2e-15 | -1/4 | -5.2e-15 |
| Delta*dxdy_epsC × dy_g_xx | 0.12499999999998485 | 1/8 | -1.5e-14 | 1/8 | -1.5e-14 |
| Delta*dxdy_Delta × dx_g_xy | 0.2500000000000025 | 1/4 | 2.5e-15 | 1/4 | 2.5e-15 |
| Delta*dxdy_Delta × dy_g_xx | -0.1249999999999942 | -1/8 | 5.8e-15 | -1/8 | 5.8e-15 |
| dx_Delta*dy_epsC × dx_g_xy | -0.24999999999999706 | -1/4 | 2.9e-15 | -1/4 | 2.9e-15 |
| dx_Delta*dy_epsC × dy_g_xx | 0.1250000000000364 | 1/8 | 3.6e-14 | 1/8 | 3.6e-14 |
| dx_Delta*dy_Delta × dx_g_xy | 0.24999999999999747 | 1/4 | -2.5e-15 | 1/4 | -2.5e-15 |
| dx_Delta*dy_Delta × dy_g_xx | -0.12500000000001452 | -1/8 | -1.5e-14 | -1/8 | -1.5e-14 |
| dy_epsC*dy_epsC × dx_g_xx | -0.5000000000000021 | -1/2 | -2.1e-15 | -1/2 | -2.1e-15 |
| dy_epsC*dy_Delta × dx_g_xx | 0.7500000000000242 | 3/4 | 2.4e-14 | 3/4 | 2.4e-14 |
| dy_epsC*dxdy_epsC × g_xx | -1.0000000000001041 | -1 | -1.0e-13 | -1 | -1.0e-13 |
| dy_epsC*dxdy_Delta × g_xx | 0.750000000000099 | 3/4 | 9.9e-14 | 3/4 | 9.9e-14 |
| dy_epsC*dxdxdxdy_epsC × 1 | 0.041666666666648984 | 1/24 | -1.8e-14 | 1/24 | -1.8e-14 |
| dy_epsC*dxdxdxdy_Delta × 1 | -0.04166666666665988 | -1/24 | 6.8e-15 | -1/24 | 6.8e-15 |
| dy_Delta*dy_Delta × dx_g_xx | -0.2500000000000086 | -1/4 | -8.6e-15 | -1/4 | -8.6e-15 |
| dy_Delta*dxdy_epsC × g_xx | 0.7500000000000302 | 3/4 | 3.0e-14 | 3/4 | 3.0e-14 |
| dy_Delta*dxdy_Delta × g_xx | -0.5000000000000338 | -1/2 | -3.4e-14 | -1/2 | -3.4e-14 |
| dy_Delta*dxdxdxdy_epsC × 1 | -0.041666666666662085 | -1/24 | 4.6e-15 | -1/24 | 4.6e-15 |
| dy_Delta*dxdxdxdy_Delta × 1 | 0.041666666666665436 | 1/24 | -1.2e-15 | 1/24 | -1.2e-15 |
| dxdy_epsC*dxdxdy_epsC × 1 | 0.12499999999999388 | 1/8 | -6.1e-15 | 1/8 | -6.1e-15 |
| dxdy_epsC*dxdxdy_Delta × 1 | -0.12499999999999388 | -1/8 | 6.1e-15 | -1/8 | 6.1e-15 |
| dxdy_Delta*dxdxdy_epsC × 1 | -0.12499999999999685 | -1/8 | 3.2e-15 | -1/8 | 3.2e-15 |
| dxdy_Delta*dxdxdy_Delta × 1 | 0.12499999999999784 | 1/8 | -2.2e-15 | 1/8 | -2.2e-15 |

## n3_xy_im  (24 terms; method ols_prune; validation 3.0e-14)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*Delta × g_xx*dx_Omega_xy | -0.0833333333333144 | -1/12 | 1.9e-14 | -1/12 | 1.9e-14 |
| Delta*Delta × g_xx*T_xxy | -0.2499999999999892 | -1/4 | 1.1e-14 | -1/4 | 1.1e-14 |
| Delta*Delta × g_xy*T_xxx | 0.2500000000000159 | 1/4 | 1.6e-14 | 1/4 | 1.6e-14 |
| Delta*dx_epsC × dxdx_Omega_xy | 0.07291666666666614 | 3/41 | -2.5e-04 | 7/96 | -5.3e-16 |
| Delta*dx_epsC × dx_T_xxy | 0.0624999999999893 | 1/16 | -1.1e-14 | 1/16 | -1.1e-14 |
| Delta*dx_epsC × dy_T_xxx | -0.020833333333336014 | -1/48 | -2.7e-15 | -1/48 | -2.7e-15 |
| Delta*dx_epsC × g_xx*Omega_xy | -0.3749999999999715 | -3/8 | 2.8e-14 | -3/8 | 2.8e-14 |
| Delta*dx_Delta × dxdx_Omega_xy | -0.07291666666666616 | -3/41 | 2.5e-04 | -7/96 | 5.1e-16 |
| Delta*dx_Delta × dx_T_xxy | -0.062499999999996225 | -1/16 | 3.8e-15 | -1/16 | 3.8e-15 |
| Delta*dx_Delta × dy_T_xxx | 0.020833333333332933 | 1/48 | -4.0e-16 | 1/48 | -4.0e-16 |
| Delta*dx_Delta × g_xx*Omega_xy | 0.25000000000001393 | 1/4 | 1.4e-14 | 1/4 | 1.4e-14 |
| Delta*dy_epsC × dx_T_xxx | -0.041666666666662855 | -1/24 | 3.8e-15 | -1/24 | 3.8e-15 |
| Delta*dy_Delta × dx_T_xxx | 0.04166666666666582 | 1/24 | -8.5e-16 | 1/24 | -8.5e-16 |
| Delta*dxdx_epsC × dx_Omega_xy | 0.12500000000000042 | 1/8 | 4.2e-16 | 1/8 | 4.2e-16 |
| Delta*dxdx_Delta × dx_Omega_xy | -0.1250000000000015 | -1/8 | -1.5e-15 | -1/8 | -1.5e-15 |
| Delta*dxdxdx_epsC × Omega_xy | 0.06250000000000133 | 1/16 | 1.3e-15 | 1/16 | 1.3e-15 |
| Delta*dxdxdx_Delta × Omega_xy | -0.06249999999999996 | -1/16 | 4.2e-17 | -1/16 | 4.2e-17 |
| dx_epsC*dx_Delta × dx_Omega_xy | 0.12499999999999581 | 1/8 | -4.2e-15 | 1/8 | -4.2e-15 |
| dx_epsC*dy_Delta × T_xxx | 0.1249999999999941 | 1/8 | -5.9e-15 | 1/8 | -5.9e-15 |
| dx_epsC*dxdx_Delta × Omega_xy | 0.06249999999999528 | 1/16 | -4.7e-15 | 1/16 | -4.7e-15 |
| dx_Delta*dx_Delta × dx_Omega_xy | -0.1249999999999975 | -1/8 | 2.5e-15 | -1/8 | 2.5e-15 |
| dx_Delta*dy_epsC × T_xxx | -0.12499999999997653 | -1/8 | 2.3e-14 | -1/8 | 2.3e-14 |
| dx_Delta*dxdx_epsC × Omega_xy | 0.12500000000000439 | 1/8 | 4.4e-15 | 1/8 | 4.4e-15 |
| dx_Delta*dxdx_Delta × Omega_xy | -0.1875000000000031 | -3/16 | -3.1e-15 | -3/16 | -3.1e-15 |

## n4_xx  (39 terms; method ols_prune; validation 2.5e-11)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*Delta × dx_g_xx*dx_g_xx | 0.015625000007065546 | 1/48 | -5.2e-03 | 1/64 | 7.1e-12 |
| Delta*dx_epsC × dxdxdx_g_xx | -0.02864583333325251 | -1/35 | -7.4e-05 | -11/384 | 8.1e-14 |
| Delta*dx_epsC × dx_Lambda_x,xxx | -0.015624999999802573 | -1/48 | 5.2e-03 | -1/64 | 2.0e-13 |
| Delta*dx_Delta × dxdxdx_g_xx | 0.028645833333316276 | 1/35 | 7.4e-05 | 11/384 | -1.7e-14 |
| Delta*dx_Delta × dx_Lambda_x,xxx | 0.015625000000142525 | 1/48 | -5.2e-03 | 1/64 | 1.4e-13 |
| Delta*dx_Delta × g_xx*dx_g_xx | 0.06250000003834831 | 1/16 | 3.8e-11 | 1/16 | 3.8e-11 |
| Delta*dxdx_epsC × dxdx_g_xx | -0.06250000000132472 | -1/16 | -1.3e-12 | -1/16 | -1.3e-12 |
| Delta*dxdx_Delta × dxdx_g_xx | 0.06250000000010542 | 1/16 | 1.1e-13 | 1/16 | 1.1e-13 |
| Delta*dxdxdx_epsC × dx_g_xx | -0.03125000000447656 | -1/32 | -4.5e-12 | -1/32 | -4.5e-12 |
| Delta*dxdxdx_Delta × dx_g_xx | 0.03125000000068922 | 1/32 | 6.9e-13 | 1/32 | 6.9e-13 |
| dx_epsC*dx_epsC × dxdx_g_xx | -0.12499999999850653 | -1/8 | 1.5e-12 | -1/8 | 1.5e-12 |
| dx_epsC*dx_epsC × Lambda_x,xxx | -0.08333333333514108 | -1/12 | -1.8e-12 | -1/12 | -1.8e-12 |
| dx_epsC*dx_Delta × dxdx_g_xx | 0.14062499999991557 | 6/43 | 1.1e-03 | 9/64 | -8.4e-14 |
| dx_epsC*dx_Delta × Lambda_x,xxx | 0.09375000000082735 | 3/32 | 8.3e-13 | 3/32 | 8.3e-13 |
| dx_epsC*dxdx_epsC × dx_g_xx | -0.5000000000066972 | -1/2 | -6.7e-12 | -1/2 | -6.7e-12 |
| dx_epsC*dxdx_Delta × dx_g_xx | 0.34375000000815553 | 11/32 | 8.2e-12 | 11/32 | 8.2e-12 |
| dx_epsC*dxdxdx_epsC × g_xx | -0.24999999994298677 | -1/4 | 5.7e-11 | -1/4 | 5.7e-11 |
| dx_epsC*dxdxdx_Delta × g_xx | 0.1874999999697845 | 3/16 | -3.0e-11 | 3/16 | -3.0e-11 |
| dx_epsC*dxdxdxdxdx_epsC × 1 | 0.005208333333380258 | 0 | 5.2e-03 | 1/192 | 4.7e-14 |
| dx_epsC*dxdxdxdxdx_Delta × 1 | -0.005208333333336024 | 0 | -5.2e-03 | -1/192 | -2.7e-15 |
| dx_Delta*dx_Delta × dxdx_g_xx | -0.015624999999887812 | -1/48 | 5.2e-03 | -1/64 | 1.1e-13 |
| dx_Delta*dx_Delta × Lambda_x,xxx | -0.010416666666982455 | -1/48 | 1.0e-02 | -1/96 | -3.2e-13 |
| dx_Delta*dx_Delta × g_xx*g_xx | 0.06250000004904845 | 1/16 | 4.9e-11 | 1/16 | 4.9e-11 |
| dx_Delta*dxdx_epsC × dx_g_xx | 0.3124999999995251 | 5/16 | -4.7e-13 | 5/16 | -4.7e-13 |
| dx_Delta*dxdx_Delta × dx_g_xx | -0.1562500000031869 | -5/32 | -3.2e-12 | -5/32 | -3.2e-12 |
| dx_Delta*dxdxdx_epsC × g_xx | 0.1875000000287253 | 3/16 | 2.9e-11 | 3/16 | 2.9e-11 |
| dx_Delta*dxdxdx_Delta × g_xx | -0.1250000000169491 | -1/8 | -1.7e-11 | -1/8 | -1.7e-11 |
| dx_Delta*dxdxdxdxdx_epsC × 1 | -0.005208333333374224 | 0 | -5.2e-03 | -1/192 | -4.1e-14 |
| dx_Delta*dxdxdxdxdx_Delta × 1 | 0.0052083333333240904 | 0 | 5.2e-03 | 1/192 | -9.2e-15 |
| dxdx_epsC*dxdx_epsC × g_xx | -0.2500000000044829 | -1/4 | -4.5e-12 | -1/4 | -4.5e-12 |
| dxdx_epsC*dxdx_Delta × g_xx | 0.37500000000074896 | 3/8 | 7.5e-13 | 3/8 | 7.5e-13 |
| dxdx_epsC*dxdxdxdx_epsC × 1 | 0.020833333336222993 | 1/48 | 2.9e-12 | 1/48 | 2.9e-12 |
| dxdx_epsC*dxdxdxdx_Delta × 1 | -0.02083333333455581 | -1/48 | -1.2e-12 | -1/48 | -1.2e-12 |
| dxdx_Delta*dxdx_Delta × g_xx | -0.1250000000005314 | -1/8 | -5.3e-13 | -1/8 | -5.3e-13 |
| dxdx_Delta*dxdxdxdx_epsC × 1 | -0.02083333333292194 | -1/48 | 4.1e-13 | -1/48 | 4.1e-13 |
| dxdx_Delta*dxdxdxdx_Delta × 1 | 0.020833333333095033 | 1/48 | -2.4e-13 | 1/48 | -2.4e-13 |
| dxdxdx_epsC*dxdxdx_epsC × 1 | 0.01562500000364778 | 1/48 | -5.2e-03 | 1/64 | 3.6e-12 |
| dxdxdx_epsC*dxdxdx_Delta × 1 | -0.03124999999880396 | -1/32 | 1.2e-12 | -1/32 | 1.2e-12 |
| dxdxdx_Delta*dxdxdx_Delta × 1 | 0.015624999998580153 | 1/48 | -5.2e-03 | 1/64 | -1.4e-12 |

## n4_xy  (90 terms; method ols_prune; validation 6.4e-13)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*Delta × Omega_xy*dx_T_xxx | 0.020833333332616808 | 1/48 | -7.2e-13 | 1/48 | -7.2e-13 |
| Delta*Delta × dx_g_xx*dx_g_xy | 0.03125000000021533 | 1/32 | 2.2e-13 | 1/32 | 2.2e-13 |
| Delta*Delta × dx_g_xx*dy_g_xx | -0.015625000000001034 | -1/48 | 5.2e-03 | -1/64 | -1.0e-15 |
| Delta*dx_epsC × dxdxdx_g_xy | -0.03645833333332883 | -1/27 | 5.8e-04 | -7/192 | 4.5e-15 |
| Delta*dx_epsC × dxdxdy_g_xx | 0.022135416666540186 | 1/45 | -8.7e-05 | 17/768 | -1.3e-13 |
| Delta*dx_epsC × dx_Lambda_x,xxy | -0.01041666666670298 | -1/48 | 1.0e-02 | -1/96 | -3.6e-14 |
| Delta*dx_epsC × dy_Lambda_x,xxx | 0.002604166666621874 | 0 | 2.6e-03 | 1/384 | -4.5e-14 |
| Delta*dx_Delta × dxdxdx_g_xy | 0.03645833333331103 | 1/27 | -5.8e-04 | 7/192 | -2.2e-14 |
| Delta*dx_Delta × dxdxdy_g_xx | -0.02213541666661097 | -1/45 | 8.7e-05 | -17/768 | 5.6e-14 |
| Delta*dx_Delta × dx_Lambda_x,xxy | 0.010416666666695617 | 1/48 | -1.0e-02 | 1/96 | 2.9e-14 |
| Delta*dx_Delta × dy_Lambda_x,xxx | -0.002604166666632914 | 0 | -2.6e-03 | -1/384 | 3.4e-14 |
| Delta*dx_Delta × g_xx*dx_g_xy | -0.062499999997468185 | -1/16 | 2.5e-12 | -1/16 | 2.5e-12 |
| Delta*dx_Delta × g_xx*dy_g_xx | 0.03124999999903459 | 1/32 | -9.7e-13 | 1/32 | -9.7e-13 |
| Delta*dx_Delta × g_xy*dx_g_xx | 0.06249999999894914 | 1/16 | -1.1e-12 | 1/16 | -1.1e-12 |
| Delta*dy_epsC × dxdxdx_g_xx | -0.014322916666693941 | -1/48 | 6.5e-03 | -11/768 | -2.7e-14 |
| Delta*dy_epsC × dx_Lambda_x,xxx | -0.007812499999927715 | 0 | -7.8e-03 | -1/128 | 7.2e-14 |
| Delta*dy_Delta × dxdxdx_g_xx | 0.014322916666673147 | 1/48 | -6.5e-03 | 11/768 | 6.5e-15 |
| Delta*dy_Delta × dx_Lambda_x,xxx | 0.0078124999999844725 | 0 | 7.8e-03 | 1/128 | -1.6e-14 |
| Delta*dy_Delta × g_xx*dx_g_xx | 0.031250000000181945 | 1/32 | 1.8e-13 | 1/32 | 1.8e-13 |
| Delta*dxdx_epsC × dxdx_g_xy | -0.06250000000015604 | -1/16 | -1.6e-13 | -1/16 | -1.6e-13 |
| Delta*dxdx_epsC × dxdy_g_xx | 0.031249999999951646 | 1/32 | -4.8e-14 | 1/32 | -4.8e-14 |
| Delta*dxdx_Delta × dxdx_g_xy | 0.0625000000000833 | 1/16 | 8.3e-14 | 1/16 | 8.3e-14 |
| Delta*dxdx_Delta × dxdy_g_xx | -0.031249999999994255 | -1/32 | 5.7e-15 | -1/32 | 5.7e-15 |
| Delta*dxdy_epsC × dxdx_g_xx | -0.03125000000001455 | -1/32 | -1.5e-14 | -1/32 | -1.5e-14 |
| Delta*dxdy_Delta × dxdx_g_xx | 0.0312500000000136 | 1/32 | 1.4e-14 | 1/32 | 1.4e-14 |
| Delta*dxdxdx_epsC × dx_g_xy | -0.031249999999970645 | -1/32 | 2.9e-14 | -1/32 | 2.9e-14 |
| Delta*dxdxdx_epsC × dy_g_xx | 0.015624999999880264 | 1/48 | -5.2e-03 | 1/64 | -1.2e-13 |
| Delta*dxdxdx_Delta × dx_g_xy | 0.0312499999999767 | 1/32 | -2.3e-14 | 1/32 | -2.3e-14 |
| Delta*dxdxdx_Delta × dy_g_xx | -0.015624999999942378 | -1/48 | 5.2e-03 | -1/64 | 5.8e-14 |
| Delta*dxdxdy_epsC × dx_g_xx | -0.015625000000011924 | -1/48 | 5.2e-03 | -1/64 | -1.2e-14 |
| Delta*dxdxdy_Delta × dx_g_xx | 0.015624999999943002 | 1/48 | -5.2e-03 | 1/64 | -5.7e-14 |
| dx_epsC*dx_Delta × dxdx_g_xy | -0.062499999999987774 | -1/16 | 1.2e-14 | -1/16 | 1.2e-14 |
| dx_epsC*dx_Delta × dxdy_g_xx | 0.03124999999944921 | 1/32 | -5.5e-13 | 1/32 | -5.5e-13 |
| dx_epsC*dy_epsC × dxdx_g_xx | -0.1250000000000286 | -1/8 | -2.9e-14 | -1/8 | -2.9e-14 |
| dx_epsC*dy_epsC × Lambda_x,xxx | -0.0833333333332186 | -1/12 | 1.1e-13 | -1/12 | 1.1e-13 |
| dx_epsC*dy_Delta × dxdx_g_xx | 0.10156249999981086 | 4/39 | -1.0e-03 | 13/128 | -1.9e-13 |
| dx_epsC*dy_Delta × Lambda_x,xxx | 0.04687500000005608 | 2/43 | 3.6e-04 | 3/64 | 5.6e-14 |
| dx_epsC*dxdx_Delta × dx_g_xy | -0.03125000000005209 | -1/32 | -5.2e-14 | -1/32 | -5.2e-14 |
| dx_epsC*dxdx_Delta × dy_g_xx | 0.015624999999353814 | 1/48 | -5.2e-03 | 1/64 | -6.5e-13 |
| dx_epsC*dxdy_epsC × dx_g_xx | -0.25000000000052475 | -1/4 | -5.2e-13 | -1/4 | -5.2e-13 |
| dx_epsC*dxdy_Delta × dx_g_xx | 0.18749999999966668 | 3/16 | -3.3e-13 | 3/16 | -3.3e-13 |
| dx_epsC*dxdxdy_epsC × g_xx | -0.12499999999770893 | -1/8 | 2.3e-12 | -1/8 | 2.3e-12 |
| dx_epsC*dxdxdy_Delta × g_xx | 0.0937499999984007 | 3/32 | -1.6e-12 | 3/32 | -1.6e-12 |
| dx_epsC*dxdxdxdxdy_epsC × 1 | 0.0026041666666833728 | 0 | 2.6e-03 | 1/384 | 1.7e-14 |
| dx_epsC*dxdxdxdxdy_Delta × 1 | -0.0026041666666605733 | 0 | -2.6e-03 | -1/384 | 6.1e-15 |
| dx_Delta*dx_Delta × dxdx_g_xy | 0.06249999999989796 | 1/16 | -1.0e-13 | 1/16 | -1.0e-13 |
| dx_Delta*dx_Delta × dxdy_g_xx | -0.031249999999688097 | -1/32 | 3.1e-13 | -1/32 | 3.1e-13 |
| dx_Delta*dy_epsC × dxdx_g_xx | 0.0703124999999408 | 3/43 | 5.5e-04 | 9/128 | -5.9e-14 |
| dx_Delta*dy_epsC × Lambda_x,xxx | 0.04687500000010437 | 2/43 | 3.6e-04 | 3/64 | 1.0e-13 |
| dx_Delta*dy_Delta × dxdx_g_xx | -0.04687499999990803 | -2/43 | -3.6e-04 | -3/64 | 9.2e-14 |
| dx_Delta*dy_Delta × Lambda_x,xxx | -0.010416666666721742 | -1/48 | 1.0e-02 | -1/96 | -5.5e-14 |
| dx_Delta*dy_Delta × g_xx*g_xx | 0.06249999999998259 | 1/16 | -1.7e-14 | 1/16 | -1.7e-14 |
| dx_Delta*dxdx_epsC × dx_g_xy | -0.06250000000048657 | -1/16 | -4.9e-13 | -1/16 | -4.9e-13 |
| dx_Delta*dxdx_epsC × dy_g_xx | 0.03125000000006604 | 1/32 | 6.6e-14 | 1/32 | 6.6e-14 |
| dx_Delta*dxdx_Delta × dx_g_xy | 0.09375000000021398 | 3/32 | 2.1e-13 | 3/32 | 2.1e-13 |
| dx_Delta*dxdx_Delta × dy_g_xx | -0.04687499999972023 | -2/43 | -3.6e-04 | -3/64 | 2.8e-13 |
| dx_Delta*dxdy_epsC × dx_g_xx | 0.15625000000044706 | 5/32 | 4.5e-13 | 5/32 | 4.5e-13 |
| dx_Delta*dxdy_Delta × dx_g_xx | -0.09374999999992142 | -3/32 | 7.9e-14 | -3/32 | 7.9e-14 |
| dx_Delta*dxdxdy_epsC × g_xx | 0.09375000000050702 | 3/32 | 5.1e-13 | 3/32 | 5.1e-13 |
| dx_Delta*dxdxdy_Delta × g_xx | -0.06250000000013683 | -1/16 | -1.4e-13 | -1/16 | -1.4e-13 |
| dx_Delta*dxdxdxdxdy_epsC × 1 | -0.0026041666666784557 | 0 | -2.6e-03 | -1/384 | -1.2e-14 |
| dx_Delta*dxdxdxdxdy_Delta × 1 | 0.0026041666666695423 | 0 | 2.6e-03 | 1/384 | 2.9e-15 |
| dy_epsC*dxdx_epsC × dx_g_xx | -0.24999999999957614 | -1/4 | 4.2e-13 | -1/4 | 4.2e-13 |
| dy_epsC*dxdx_Delta × dx_g_xx | 0.1718749999997949 | 6/35 | 4.5e-04 | 11/64 | -2.1e-13 |
| dy_epsC*dxdxdx_epsC × g_xx | -0.1250000000028959 | -1/8 | -2.9e-12 | -1/8 | -2.9e-12 |
| dy_epsC*dxdxdx_Delta × g_xx | 0.09375000000161712 | 3/32 | 1.6e-12 | 3/32 | 1.6e-12 |
| dy_epsC*dxdxdxdxdx_epsC × 1 | 0.002604166666639128 | 0 | 2.6e-03 | 1/384 | -2.8e-14 |
| dy_epsC*dxdxdxdxdx_Delta × 1 | -0.002604166666652124 | 0 | -2.6e-03 | -1/384 | 1.5e-14 |
| dy_Delta*dxdx_epsC × dx_g_xx | 0.18749999999965952 | 3/16 | -3.4e-13 | 3/16 | -3.4e-13 |
| dy_Delta*dxdx_Delta × dx_g_xx | -0.10937499999985578 | -5/46 | -6.8e-04 | -7/64 | 1.4e-13 |
| dy_Delta*dxdxdx_epsC × g_xx | 0.09375000000086756 | 3/32 | 8.7e-13 | 3/32 | 8.7e-13 |
| dy_Delta*dxdxdx_Delta × g_xx | -0.0625000000005081 | -1/16 | -5.1e-13 | -1/16 | -5.1e-13 |
| dy_Delta*dxdxdxdxdx_epsC × 1 | -0.002604166666647487 | 0 | -2.6e-03 | -1/384 | 1.9e-14 |
| dy_Delta*dxdxdxdxdx_Delta × 1 | 0.00260416666665655 | 0 | 2.6e-03 | 1/384 | -1.0e-14 |
| dxdx_epsC*dxdy_epsC × g_xx | -0.2500000000024364 | -1/4 | -2.4e-12 | -1/4 | -2.4e-12 |
| dxdx_epsC*dxdy_Delta × g_xx | 0.18750000000098468 | 3/16 | 9.8e-13 | 3/16 | 9.8e-13 |
| dxdx_epsC*dxdxdxdy_epsC × 1 | 0.010416666666739747 | 1/48 | -1.0e-02 | 1/96 | 7.3e-14 |
| dxdx_epsC*dxdxdxdy_Delta × 1 | -0.010416666666659854 | 0 | -1.0e-02 | -1/96 | 6.8e-15 |
| dxdx_Delta*dxdy_epsC × g_xx | 0.1875000000014618 | 3/16 | 1.5e-12 | 3/16 | 1.5e-12 |
| dxdx_Delta*dxdy_Delta × g_xx | -0.12500000000063957 | -1/8 | -6.4e-13 | -1/8 | -6.4e-13 |
| dxdx_Delta*dxdxdxdy_epsC × 1 | -0.010416666666779198 | -1/48 | 1.0e-02 | -1/96 | -1.1e-13 |
| dxdx_Delta*dxdxdxdy_Delta × 1 | 0.010416666666704925 | 1/48 | -1.0e-02 | 1/96 | 3.8e-14 |
| dxdy_epsC*dxdxdxdx_epsC × 1 | 0.01041666666677669 | 1/48 | -1.0e-02 | 1/96 | 1.1e-13 |
| dxdy_epsC*dxdxdxdx_Delta × 1 | -0.010416666666701612 | -1/48 | 1.0e-02 | -1/96 | -3.5e-14 |
| dxdy_Delta*dxdxdxdx_epsC × 1 | -0.010416666666744437 | -1/48 | 1.0e-02 | -1/96 | -7.8e-14 |
| dxdy_Delta*dxdxdxdx_Delta × 1 | 0.010416666666692437 | 1/48 | -1.0e-02 | 1/96 | 2.6e-14 |
| dxdxdx_epsC*dxdxdy_epsC × 1 | 0.015625000000181997 | 1/48 | -5.2e-03 | 1/64 | 1.8e-13 |
| dxdxdx_epsC*dxdxdy_Delta × 1 | -0.015625000000125684 | -1/48 | 5.2e-03 | -1/64 | -1.3e-13 |
| dxdxdx_Delta*dxdxdy_epsC × 1 | -0.0156250000000634 | -1/48 | 5.2e-03 | -1/64 | -6.3e-14 |
| dxdxdx_Delta*dxdxdy_Delta × 1 | 0.015625000000055105 | 1/48 | -5.2e-03 | 1/64 | 5.5e-14 |

## n4_yy  (76 terms; method ols_prune; validation 1.2e-12)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*Delta × g_xx*dxdx_g_yy | 0.12499999999992957 | 1/8 | -7.0e-14 | 1/8 | -7.0e-14 |
| Delta*Delta × g_xy*dxdx_g_xy | -0.2499999999996011 | -1/4 | 4.0e-13 | -1/4 | 4.0e-13 |
| Delta*Delta × g_yy*dxdx_g_xx | 0.12500000000009456 | 1/8 | 9.5e-14 | 1/8 | 9.5e-14 |
| Delta*Delta × Omega_xy*dxdx_Omega_xy | 0.02083333333331652 | 1/48 | -1.7e-14 | 1/48 | -1.7e-14 |
| Delta*Delta × Omega_xy*dy_T_xxx | 0.04166666666665239 | 1/24 | -1.4e-14 | 1/24 | -1.4e-14 |
| Delta*Delta × dx_g_xx*dx_g_yy | 0.18749999999999817 | 3/16 | -1.8e-15 | 3/16 | -1.8e-15 |
| Delta*Delta × dx_g_xy*dx_g_xy | -0.18750000000013095 | -3/16 | -1.3e-13 | -3/16 | -1.3e-13 |
| Delta*Delta × dx_g_xy*dy_g_xx | 0.062499999999258676 | 1/16 | -7.4e-13 | 1/16 | -7.4e-13 |
| Delta*Delta × dy_g_xx*dy_g_xx | -0.04687499999965035 | -2/43 | -3.6e-04 | -3/64 | 3.5e-13 |
| Delta*dx_Delta × g_xx*dx_g_yy | 0.49999999999951544 | 1/2 | -4.8e-13 | 1/2 | -4.8e-13 |
| Delta*dx_Delta × g_xy*dx_g_xy | -0.99999999999844 | -1 | 1.6e-12 | -1 | 1.6e-12 |
| Delta*dx_Delta × g_yy*dx_g_xx | 0.5000000000004843 | 1/2 | 4.8e-13 | 1/2 | 4.8e-13 |
| Delta*dy_epsC × dxdxdx_g_xy | -0.07291666666672875 | -3/41 | 2.5e-04 | -7/96 | -6.2e-14 |
| Delta*dy_epsC × dxdxdy_g_xx | 0.044270833333335466 | 2/45 | -1.7e-04 | 17/384 | 2.1e-15 |
| Delta*dy_epsC × dx_Lambda_x,xxy | -0.02083333333322426 | -1/48 | 1.1e-13 | -1/48 | 1.1e-13 |
| Delta*dy_epsC × dy_Lambda_x,xxx | 0.0052083333332001045 | 0 | 5.2e-03 | 1/192 | -1.3e-13 |
| Delta*dy_Delta × dxdxdx_g_xy | 0.07291666666669959 | 3/41 | -2.5e-04 | 7/96 | 3.3e-14 |
| Delta*dy_Delta × dxdxdy_g_xx | -0.04427083333332948 | -2/45 | 1.7e-04 | -17/384 | 3.9e-15 |
| Delta*dy_Delta × dx_Lambda_x,xxy | 0.020833333333279438 | 1/48 | -5.4e-14 | 1/48 | -5.4e-14 |
| Delta*dy_Delta × dy_Lambda_x,xxx | -0.00520833333326424 | 0 | -5.2e-03 | -1/192 | 6.9e-14 |
| Delta*dy_Delta × g_xx*dx_g_xy | -0.12500000000124736 | -1/8 | -1.2e-12 | -1/8 | -1.2e-12 |
| Delta*dy_Delta × g_xx*dy_g_xx | 0.06250000000085434 | 1/16 | 8.5e-13 | 1/16 | 8.5e-13 |
| Delta*dy_Delta × g_xy*dx_g_xx | 0.12500000000062048 | 1/8 | 6.2e-13 | 1/8 | 6.2e-13 |
| Delta*dxdx_Delta × g_xx*g_yy | 0.2500000000000682 | 1/4 | 6.8e-14 | 1/4 | 6.8e-14 |
| Delta*dxdx_Delta × g_xy*g_xy | -0.24999999999850822 | -1/4 | 1.5e-12 | -1/4 | 1.5e-12 |
| Delta*dxdy_epsC × dxdx_g_xy | -0.12499999999991923 | -1/8 | 8.1e-14 | -1/8 | 8.1e-14 |
| Delta*dxdy_epsC × dxdy_g_xx | 0.062499999999939264 | 1/16 | -6.1e-14 | 1/16 | -6.1e-14 |
| Delta*dxdy_Delta × dxdx_g_xy | 0.12499999999998293 | 1/8 | -1.7e-14 | 1/8 | -1.7e-14 |
| Delta*dxdy_Delta × dxdy_g_xx | -0.06249999999984774 | -1/16 | 1.5e-13 | -1/16 | 1.5e-13 |
| Delta*dxdxdy_epsC × dx_g_xy | -0.06249999999984267 | -1/16 | 1.6e-13 | -1/16 | 1.6e-13 |
| Delta*dxdxdy_epsC × dy_g_xx | 0.0312500000002819 | 1/32 | 2.8e-13 | 1/32 | 2.8e-13 |
| Delta*dxdxdy_Delta × dx_g_xy | 0.06250000000007941 | 1/16 | 7.9e-14 | 1/16 | 7.9e-14 |
| Delta*dxdxdy_Delta × dy_g_xx | -0.031249999999954824 | -1/32 | 4.5e-14 | -1/32 | 4.5e-14 |
| dx_Delta*dx_Delta × g_xx*g_yy | 0.25000000000026174 | 1/4 | 2.6e-13 | 1/4 | 2.6e-13 |
| dx_Delta*dx_Delta × g_xy*g_xy | -0.2499999999997462 | -1/4 | 2.5e-13 | -1/4 | 2.5e-13 |
| dx_Delta*dy_epsC × dxdx_g_xy | -0.1250000000002498 | -1/8 | -2.5e-13 | -1/8 | -2.5e-13 |
| dx_Delta*dy_epsC × dxdy_g_xx | 0.0624999999999812 | 1/16 | -1.9e-14 | 1/16 | -1.9e-14 |
| dx_Delta*dy_Delta × dxdx_g_xy | 0.12500000000013597 | 1/8 | 1.4e-13 | 1/8 | 1.4e-13 |
| dx_Delta*dy_Delta × dxdy_g_xx | -0.06249999999997363 | -1/16 | 2.6e-14 | -1/16 | 2.6e-14 |
| dx_Delta*dxdy_epsC × dx_g_xy | -0.12499999999987678 | -1/8 | 1.2e-13 | -1/8 | 1.2e-13 |
| dx_Delta*dxdy_epsC × dy_g_xx | 0.06249999999917533 | 1/16 | -8.2e-13 | 1/16 | -8.2e-13 |
| dx_Delta*dxdy_Delta × dx_g_xy | 0.1249999999998607 | 1/8 | -1.4e-13 | 1/8 | -1.4e-13 |
| dx_Delta*dxdy_Delta × dy_g_xx | -0.062499999999214656 | -1/16 | 7.9e-13 | -1/16 | 7.9e-13 |
| dy_epsC*dy_epsC × dxdx_g_xx | -0.12499999999999317 | -1/8 | 6.8e-15 | -1/8 | 6.8e-15 |
| dy_epsC*dy_epsC × Lambda_x,xxx | -0.0833333333333435 | -1/12 | -1.0e-14 | -1/12 | -1.0e-14 |
| dy_epsC*dy_Delta × dxdx_g_xx | 0.20312500000003678 | 9/44 | -1.4e-03 | 13/64 | 3.7e-14 |
| dy_epsC*dy_Delta × Lambda_x,xxx | 0.0937499999998704 | 3/32 | -1.3e-13 | 3/32 | -1.3e-13 |
| dy_epsC*dxdx_Delta × dx_g_xy | -0.06249999999992944 | -1/16 | 7.1e-14 | -1/16 | 7.1e-14 |
| dy_epsC*dxdx_Delta × dy_g_xx | 0.031249999999634265 | 1/32 | -3.7e-13 | 1/32 | -3.7e-13 |
| dy_epsC*dxdy_epsC × dx_g_xx | -0.5000000000003643 | -1/2 | -3.6e-13 | -1/2 | -3.6e-13 |
| dy_epsC*dxdy_Delta × dx_g_xx | 0.3750000000002158 | 3/8 | 2.2e-13 | 3/8 | 2.2e-13 |
| dy_epsC*dxdxdy_epsC × g_xx | -0.24999999999951142 | -1/4 | 4.9e-13 | -1/4 | 4.9e-13 |
| dy_epsC*dxdxdy_Delta × g_xx | 0.18749999999953562 | 3/16 | -4.6e-13 | 3/16 | -4.6e-13 |
| dy_epsC*dxdxdxdxdy_epsC × 1 | 0.005208333333168844 | 0 | 5.2e-03 | 1/192 | -1.6e-13 |
| dy_epsC*dxdxdxdxdy_Delta × 1 | -0.005208333333238639 | 0 | -5.2e-03 | -1/192 | 9.5e-14 |
| dy_Delta*dy_Delta × dxdx_g_xx | -0.07812500000000948 | -3/38 | 8.2e-04 | -5/64 | -9.5e-15 |
| dy_Delta*dy_Delta × Lambda_x,xxx | -0.01041666666660804 | 0 | -1.0e-02 | -1/96 | 5.9e-14 |
| dy_Delta*dy_Delta × g_xx*g_xx | 0.06250000000043726 | 1/16 | 4.4e-13 | 1/16 | 4.4e-13 |
| dy_Delta*dxdx_Delta × dx_g_xy | 0.06249999999991465 | 1/16 | -8.5e-14 | 1/16 | -8.5e-14 |
| dy_Delta*dxdx_Delta × dy_g_xx | -0.031249999999752524 | -1/32 | 2.5e-13 | -1/32 | 2.5e-13 |
| dy_Delta*dxdy_epsC × dx_g_xx | 0.3750000000000846 | 3/8 | 8.5e-14 | 3/8 | 8.5e-14 |
| dy_Delta*dxdy_Delta × dx_g_xx | -0.24999999999996736 | -1/4 | 3.3e-14 | -1/4 | 3.3e-14 |
| dy_Delta*dxdxdy_epsC × g_xx | 0.18750000000007483 | 3/16 | 7.5e-14 | 3/16 | 7.5e-14 |
| dy_Delta*dxdxdy_Delta × g_xx | -0.12499999999967523 | -1/8 | 3.2e-13 | -1/8 | 3.2e-13 |
| dy_Delta*dxdxdxdxdy_epsC × 1 | -0.0052083333332622024 | 0 | -5.2e-03 | -1/192 | 7.1e-14 |
| dy_Delta*dxdxdxdxdy_Delta × 1 | 0.00520833333329064 | 0 | 5.2e-03 | 1/192 | -4.3e-14 |
| dxdy_epsC*dxdy_epsC × g_xx | -0.2500000000000938 | -1/4 | -9.4e-14 | -1/4 | -9.4e-14 |
| dxdy_epsC*dxdy_Delta × g_xx | 0.37499999999916633 | 3/8 | -8.3e-13 | 3/8 | -8.3e-13 |
| dxdy_epsC*dxdxdxdy_epsC × 1 | 0.020833333333526063 | 1/48 | 1.9e-13 | 1/48 | 1.9e-13 |
| dxdy_epsC*dxdxdxdy_Delta × 1 | -0.020833333333503845 | -1/48 | -1.7e-13 | -1/48 | -1.7e-13 |
| dxdy_Delta*dxdy_Delta × g_xx | -0.12499999999938302 | -1/8 | 6.2e-13 | -1/8 | 6.2e-13 |
| dxdy_Delta*dxdxdxdy_epsC × 1 | -0.02083333333350656 | -1/48 | -1.7e-13 | -1/48 | -1.7e-13 |
| dxdy_Delta*dxdxdxdy_Delta × 1 | 0.020833333333421872 | 1/48 | 8.9e-14 | 1/48 | 8.9e-14 |
| dxdxdy_epsC*dxdxdy_epsC × 1 | 0.0156250000000228 | 1/48 | -5.2e-03 | 1/64 | 2.3e-14 |
| dxdxdy_epsC*dxdxdy_Delta × 1 | -0.031250000000106866 | -1/32 | -1.1e-13 | -1/32 | -1.1e-13 |
| dxdxdy_Delta*dxdxdy_Delta × 1 | 0.01562499999999983 | 1/48 | -5.2e-03 | 1/64 | -1.7e-16 |

## n4_xy_im  (53 terms; method ols_prune; validation 9.3e-13)

| Term | Coefficient | p/q (q ≤ 48) | deviation | p/q (q ≤ 4000) | deviation |
|---|---|---|---|---|---|
| Delta*Delta × Omega_xy*dxdx_g_xx | -0.03124999999931471 | -1/32 | 6.9e-13 | -1/32 | 6.9e-13 |
| Delta*Delta × dx_g_xx*dx_Omega_xy | -0.03125000000020812 | -1/32 | -2.1e-13 | -1/32 | -2.1e-13 |
| Delta*dx_epsC × dxdxdx_Omega_xy | 0.015624999999996125 | 1/48 | -5.2e-03 | 1/64 | -3.9e-15 |
| Delta*dx_epsC × dxdx_T_xxy | 0.03125000000003836 | 1/32 | 3.8e-14 | 1/32 | 3.8e-14 |
| Delta*dx_epsC × dxdy_T_xxx | -0.010416666666502445 | 0 | -1.0e-02 | -1/96 | 1.6e-13 |
| Delta*dx_epsC × g_xx*dx_Omega_xy | -0.4374999999988158 | -7/16 | 1.2e-12 | -7/16 | 1.2e-12 |
| Delta*dx_epsC × g_xx*T_xxy | -0.7499999999941634 | -3/4 | 5.8e-12 | -3/4 | 5.8e-12 |
| Delta*dx_epsC × g_xy*T_xxx | 0.7500000000038087 | 3/4 | 3.8e-12 | 3/4 | 3.8e-12 |
| Delta*dx_Delta × dxdxdx_Omega_xy | -0.015624999999998241 | -1/48 | 5.2e-03 | -1/64 | 1.8e-15 |
| Delta*dx_Delta × dxdx_T_xxy | -0.031249999999996017 | -1/32 | 4.0e-15 | -1/32 | 4.0e-15 |
| Delta*dx_Delta × dxdy_T_xxx | 0.010416666666580377 | 0 | 1.0e-02 | 1/96 | -8.6e-14 |
| Delta*dx_Delta × g_xx*dx_Omega_xy | 0.2083333333341878 | 5/24 | 8.5e-13 | 5/24 | 8.5e-13 |
| Delta*dx_Delta × g_xx*T_xxy | 0.2500000000044838 | 1/4 | 4.5e-12 | 1/4 | 4.5e-12 |
| Delta*dx_Delta × g_xy*T_xxx | -0.2500000000079707 | -1/4 | -8.0e-12 | -1/4 | -8.0e-12 |
| Delta*dy_epsC × dxdx_T_xxx | -0.020833333333289884 | -1/48 | 4.3e-14 | -1/48 | 4.3e-14 |
| Delta*dy_Delta × dxdx_T_xxx | 0.020833333333313796 | 1/48 | -2.0e-14 | 1/48 | -2.0e-14 |
| Delta*dxdx_epsC × dxdx_Omega_xy | 0.0364583333333852 | 1/27 | -5.8e-04 | 7/192 | 5.2e-14 |
| Delta*dxdx_epsC × dx_T_xxy | 0.03125000000064328 | 1/32 | 6.4e-13 | 1/32 | 6.4e-13 |
| Delta*dxdx_epsC × dy_T_xxx | -0.010416666667028946 | -1/48 | 1.0e-02 | -1/96 | -3.6e-13 |
| Delta*dxdx_epsC × g_xx*Omega_xy | -0.18749999999960132 | -3/16 | 4.0e-13 | -3/16 | 4.0e-13 |
| Delta*dxdx_Delta × dxdx_Omega_xy | -0.03645833333333178 | -1/27 | 5.8e-04 | -7/192 | 1.6e-15 |
| Delta*dxdx_Delta × dx_T_xxy | -0.03125000000028286 | -1/32 | -2.8e-13 | -1/32 | -2.8e-13 |
| Delta*dxdx_Delta × dy_T_xxx | 0.010416666666861195 | 1/48 | -1.0e-02 | 1/96 | 1.9e-13 |
| Delta*dxdx_Delta × g_xx*Omega_xy | 0.12500000000103464 | 1/8 | 1.0e-12 | 1/8 | 1.0e-12 |
| Delta*dxdy_epsC × dx_T_xxx | -0.020833333332873117 | -1/48 | 4.6e-13 | -1/48 | 4.6e-13 |
| Delta*dxdy_Delta × dx_T_xxx | 0.020833333333106108 | 1/48 | -2.3e-13 | 1/48 | -2.3e-13 |
| Delta*dxdxdx_epsC × dx_Omega_xy | 0.031249999999977983 | 1/32 | -2.2e-14 | 1/32 | -2.2e-14 |
| Delta*dxdxdx_Delta × dx_Omega_xy | -0.031249999999981102 | -1/32 | 1.9e-14 | -1/32 | 1.9e-14 |
| Delta*dxdxdxdx_epsC × Omega_xy | 0.010416666666559682 | 0 | 1.0e-02 | 1/96 | -1.1e-13 |
| Delta*dxdxdxdx_Delta × Omega_xy | -0.010416666666701477 | -1/48 | 1.0e-02 | -1/96 | -3.5e-14 |
| dx_epsC*dx_Delta × dxdx_Omega_xy | 0.03645833333331757 | 1/27 | -5.8e-04 | 7/192 | -1.6e-14 |
| dx_epsC*dx_Delta × dx_T_xxy | 0.03125000000014101 | 1/32 | 1.4e-13 | 1/32 | 1.4e-13 |
| dx_epsC*dx_Delta × dy_T_xxx | -0.010416666666327113 | 0 | -1.0e-02 | -1/96 | 3.4e-13 |
| dx_epsC*dx_Delta × g_xx*Omega_xy | -0.18749999999748057 | -3/16 | 2.5e-12 | -3/16 | 2.5e-12 |
| dx_epsC*dy_Delta × dx_T_xxx | 0.0625000000002871 | 1/16 | 2.9e-13 | 1/16 | 2.9e-13 |
| dx_epsC*dxdx_Delta × dx_Omega_xy | 0.031249999999987566 | 1/32 | -1.2e-14 | 1/32 | -1.2e-14 |
| dx_epsC*dxdy_Delta × T_xxx | 0.06249999999875011 | 1/16 | -1.2e-12 | 1/16 | -1.2e-12 |
| dx_epsC*dxdxdx_Delta × Omega_xy | 0.010416666666539615 | 0 | 1.0e-02 | 1/96 | -1.3e-13 |
| dx_Delta*dx_Delta × dxdx_Omega_xy | -0.03645833333332615 | -1/27 | 5.8e-04 | -7/192 | 7.2e-15 |
| dx_Delta*dx_Delta × dx_T_xxy | -0.031249999999939555 | -1/32 | 6.0e-14 | -1/32 | 6.0e-14 |
| dx_Delta*dx_Delta × dy_T_xxx | 0.01041666666652178 | 0 | 1.0e-02 | 1/96 | -1.4e-13 |
| dx_Delta*dx_Delta × g_xx*Omega_xy | 0.12499999999738717 | 1/8 | -2.6e-12 | 1/8 | -2.6e-12 |
| dx_Delta*dy_epsC × dx_T_xxx | -0.08333333333348393 | -1/12 | -1.5e-13 | -1/12 | -1.5e-13 |
| dx_Delta*dy_Delta × dx_T_xxx | 0.02083333333324224 | 1/48 | -9.1e-14 | 1/48 | -9.1e-14 |
| dx_Delta*dxdx_epsC × dx_Omega_xy | 0.06250000000023703 | 1/16 | 2.4e-13 | 1/16 | 2.4e-13 |
| dx_Delta*dxdx_Delta × dx_Omega_xy | -0.09374999999996633 | -3/32 | 3.4e-14 | -3/32 | 3.4e-14 |
| dx_Delta*dxdy_epsC × T_xxx | -0.062499999998927726 | -1/16 | 1.1e-12 | -1/16 | 1.1e-12 |
| dx_Delta*dxdxdx_epsC × Omega_xy | 0.03125000000019802 | 1/32 | 2.0e-13 | 1/32 | 2.0e-13 |
| dx_Delta*dxdxdx_Delta × Omega_xy | -0.04166666666660751 | -1/24 | 5.9e-14 | -1/24 | 5.9e-14 |
| dy_epsC*dxdx_Delta × T_xxx | -0.06249999999996382 | -1/16 | 3.6e-14 | -1/16 | 3.6e-14 |
| dy_Delta*dxdx_epsC × T_xxx | 0.06250000000006285 | 1/16 | 6.3e-14 | 1/16 | 6.3e-14 |
| dxdx_epsC*dxdx_Delta × Omega_xy | 0.03125000000005953 | 1/32 | 6.0e-14 | 1/32 | 6.0e-14 |
| dxdx_Delta*dxdx_Delta × Omega_xy | -0.03124999999983268 | -1/32 | 1.7e-13 | -1/32 | 1.7e-13 |

