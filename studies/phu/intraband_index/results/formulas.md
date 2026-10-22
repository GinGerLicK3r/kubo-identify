# Phase 2b: fitted centred coefficients C1–C4 in index form

Source: `fit.py` → `results/fit_C<n>.json`, `results/selection_freeze_C<n>.json`; rendered by `formulas.py`.
Free indices i, j; dummy indices h, k, l, m are contracted with q^h q^k q^l q^m (so only their symmetric part matters).
Centred correlator: F^{VV}_ij[c − q/2, q] = v^V_i v^V_j + C1_{ij,h}q^h + C2_{ij,hk}q^hq^k + … .

## C1

Frozen predictor: 1 columns; validation max 3.9e-15; condition number 1.0e+00; max fraction deviation 8.9e-16.

C1_{ij,h} q^h = i q^h × [

  + 1/2 Δ v^V_i Ω_hj
  − 1/2 Δ v^V_j Ω_hi
  ]

| Column (as fitted, with its i↔j partner) | Coefficient | Fraction | Deviation |
|---|---|---|---|
| Δ v^V_i Ω_hj  (− i↔j) | 1.0000000000000009 | 1 | 8.9e-16 |

## C2

Frozen predictor: 5 columns; validation max 8.4e-15; condition number 6.5e+00; max fraction deviation 7.2e-15.

C2_{ij,hk} q^hq^k = q^hq^k × [

  + 1/4 Δ Δ Ω_hi Ω_kj
  − 1/4 Δ v^V_i ∂_h g_kj
  − 1/4 Δ v^V_j ∂_h g_ki
  + 1/8 Δ v^V_i ∂_j g_hk
  + 1/8 Δ v^V_j ∂_i g_hk
  − 1/4 ∂_i Δ v^V_j g_hk
  − 1/4 ∂_j Δ v^V_i g_hk
  − 1 v^V_i v^V_j g_hk
  ]

| Column (as fitted, with its i↔j partner) | Coefficient | Fraction | Deviation |
|---|---|---|---|
| Δ Δ Ω_hi Ω_kj  (+ i↔j) | 0.25000000000000006 | 1/4 | 5.6e-17 |
| Δ v^V_i ∂_h g_kj  (+ i↔j) | -0.49999999999999845 | -1/2 | 1.6e-15 |
| Δ v^V_i ∂_j g_hk  (+ i↔j) | 0.2499999999999992 | 1/4 | -8.0e-16 |
| ∂_i Δ v^V_j g_hk  (+ i↔j) | -0.5000000000000072 | -1/2 | -7.2e-15 |
| v^V_i v^V_j g_hk  (+ i↔j) | -0.999999999999994 | -1 | 6.0e-15 |

## C3

Frozen predictor: 8 columns; validation max 4.9e-15; condition number 1.1e+01; max fraction deviation 2.8e-15.

C3_{ij,hkl} q^hq^kq^l = i q^hq^kq^l × [

  + 1/8 Δ Δ Ω_hi ∂_k g_lj
  − 1/8 Δ Δ Ω_hj ∂_k g_li
  − 1/16 Δ Δ Ω_hi ∂_j g_kl
  + 1/16 Δ Δ Ω_hj ∂_i g_kl
  − 1/8 Δ ∂_i Δ Ω_hj g_kl
  + 1/8 Δ ∂_j Δ Ω_hi g_kl
  − 3/8 Δ v^V_i Ω_hj g_kl
  + 3/8 Δ v^V_j Ω_hi g_kl
  + 1/96 Δ v^V_i ∂_h∂_k Ω_lj
  − 1/96 Δ v^V_j ∂_h∂_k Ω_li
  + 1/16 Δ v^V_i ∂_h T_klj
  − 1/16 Δ v^V_j ∂_h T_kli
  − 1/48 Δ v^V_i ∂_j T_hkl
  + 1/48 Δ v^V_j ∂_i T_hkl
  − 1/8 ∂_i Δ v^V_j T_hkl
  + 1/8 ∂_j Δ v^V_i T_hkl
  ]

| Column (as fitted, with its i↔j partner) | Coefficient | Fraction | Deviation |
|---|---|---|---|
| Δ Δ Ω_hi ∂_k g_lj  (− i↔j) | 0.25000000000000283 | 1/4 | 2.8e-15 |
| Δ Δ Ω_hi ∂_j g_kl  (− i↔j) | -0.12500000000000233 | -1/8 | -2.3e-15 |
| Δ ∂_i Δ Ω_hj g_kl  (− i↔j) | -0.24999999999999786 | -1/4 | 2.1e-15 |
| Δ v^V_i Ω_hj g_kl  (− i↔j) | -0.750000000000002 | -3/4 | -2.0e-15 |
| Δ v^V_i ∂_h∂_k Ω_lj  (− i↔j) | 0.020833333333333252 | 1/48 | -8.0e-17 |
| Δ v^V_i ∂_h T_klj  (− i↔j) | 0.12499999999999964 | 1/8 | -3.6e-16 |
| Δ v^V_i ∂_j T_hkl  (− i↔j) | -0.04166666666666638 | -1/24 | 2.8e-16 |
| ∂_i Δ v^V_j T_hkl  (− i↔j) | -0.24999999999999958 | -1/4 | 4.2e-16 |

## C4

Frozen predictor: 22 columns; validation max 5.3e-14; condition number 2.5e+02; max fraction deviation 9.2e-15.

C4_{ij,hklm} q^hq^kq^lq^m = q^hq^kq^lq^m × [

  − 1/8 Δ Δ Ω_hi Ω_kj g_lm
  + 1/192 Δ Δ Ω_hi ∂_k∂_l Ω_mj
  + 1/192 Δ Δ Ω_hj ∂_k∂_l Ω_mi
  + 1/32 Δ Δ Ω_hi ∂_k T_lmj
  + 1/32 Δ Δ Ω_hj ∂_k T_lmi
  − 1/96 Δ Δ Ω_hi ∂_j T_klm
  − 1/96 Δ Δ Ω_hj ∂_i T_klm
  + 1/16 Δ Δ ∂_h g_ki ∂_l g_mj
  − 1/32 Δ Δ ∂_h g_ki ∂_j g_lm
  − 1/32 Δ Δ ∂_h g_kj ∂_i g_lm
  + 1/64 Δ Δ ∂_i g_hk ∂_j g_lm
  + 1/16 Δ ∂_i Δ Ω_hj T_klm
  + 1/16 Δ ∂_j Δ Ω_hi T_klm
  + 1/16 Δ ∂_i Δ g_hk ∂_l g_mj
  + 1/16 Δ ∂_j Δ g_hk ∂_l g_mi
  − 1/32 Δ ∂_i Δ g_hk ∂_j g_lm
  − 1/32 Δ ∂_j Δ g_hk ∂_i g_lm
  − 1/96 Δ v^V_i ∂_h Λ_{k,lmj}
  − 1/96 Δ v^V_j ∂_h Λ_{k,lmi}
  + 1/384 Δ v^V_i ∂_j Λ_{h,klm}
  + 1/384 Δ v^V_j ∂_i Λ_{h,klm}
  + 1/16 Δ v^V_i Ω_hj T_klm
  + 1/16 Δ v^V_j Ω_hi T_klm
  + 1/8 Δ v^V_i g_hk ∂_l g_mj
  + 1/8 Δ v^V_j g_hk ∂_l g_mi
  − 1/16 Δ v^V_i g_hk ∂_j g_lm
  − 1/16 Δ v^V_j g_hk ∂_i g_lm
  − 1/16 Δ v^V_i g_hj ∂_k g_lm
  − 1/16 Δ v^V_j g_hi ∂_k g_lm
  − 1/192 Δ v^V_i ∂_h∂_k∂_l g_mj
  − 1/192 Δ v^V_j ∂_h∂_k∂_l g_mi
  + 5/768 Δ v^V_i ∂_h∂_k∂_j g_lm
  + 5/768 Δ v^V_j ∂_h∂_k∂_i g_lm
  + 1/16 ∂_i Δ ∂_j Δ g_hk g_lm
  − 7/192 ∂_i Δ v^V_j Λ_{h,klm}
  − 7/192 ∂_j Δ v^V_i Λ_{h,klm}
  + 1/128 ∂_i Δ v^V_j ∂_h∂_k g_lm
  + 1/128 ∂_j Δ v^V_i ∂_h∂_k g_lm
  − 1/12 v^V_i v^V_j Λ_{h,klm}
  ]

| Column (as fitted, with its i↔j partner) | Coefficient | Fraction | Deviation |
|---|---|---|---|
| Δ Δ Ω_hi Ω_kj g_lm  (+ i↔j) | -0.12500000000000663 | -1/8 | -6.6e-15 |
| Δ Δ Ω_hi ∂_k∂_l Ω_mj  (+ i↔j) | 0.010416666666666664 | 1/96 | -1.7e-18 |
| Δ Δ Ω_hi ∂_k T_lmj  (+ i↔j) | 0.06250000000000057 | 1/16 | 5.7e-16 |
| Δ Δ Ω_hi ∂_j T_klm  (+ i↔j) | -0.020833333333333173 | -1/48 | 1.6e-16 |
| Δ Δ ∂_h g_ki ∂_l g_mj  (+ i↔j) | 0.0625000000000011 | 1/16 | 1.1e-15 |
| Δ Δ ∂_h g_ki ∂_j g_lm  (+ i↔j) | -0.06249999999999992 | -1/16 | 8.3e-17 |
| Δ Δ ∂_i g_hk ∂_j g_lm  (+ i↔j) | 0.015624999999999847 | 1/64 | -1.5e-16 |
| Δ ∂_i Δ Ω_hj T_klm  (+ i↔j) | 0.12499999999999377 | 1/8 | -6.2e-15 |
| Δ ∂_i Δ g_hk ∂_l g_mj  (+ i↔j) | 0.12499999999999907 | 1/8 | -9.3e-16 |
| Δ ∂_i Δ g_hk ∂_j g_lm  (+ i↔j) | -0.06250000000000043 | -1/16 | -4.3e-16 |
| Δ v^V_i ∂_h Λ_{k,lmj}  (+ i↔j) | -0.020833333333333304 | -1/48 | 2.8e-17 |
| Δ v^V_i ∂_j Λ_{h,klm}  (+ i↔j) | 0.005208333333333241 | 1/192 | -9.2e-17 |
| Δ v^V_i Ω_hj T_klm  (+ i↔j) | 0.12500000000000916 | 1/8 | 9.2e-15 |
| Δ v^V_i g_hk ∂_l g_mj  (+ i↔j) | 0.2500000000000092 | 1/4 | 9.2e-15 |
| Δ v^V_i g_hk ∂_j g_lm  (+ i↔j) | -0.12500000000000497 | -1/8 | -5.0e-15 |
| Δ v^V_i g_hj ∂_k g_lm  (+ i↔j) | -0.1250000000000034 | -1/8 | -3.4e-15 |
| Δ v^V_i ∂_h∂_k∂_l g_mj  (+ i↔j) | -0.01041666666666669 | -1/96 | -2.4e-17 |
| Δ v^V_i ∂_h∂_k∂_j g_lm  (+ i↔j) | 0.013020833333333327 | 5/384 | -6.9e-18 |
| ∂_i Δ ∂_j Δ g_hk g_lm  (+ i↔j) | 0.06249999999999968 | 1/16 | -3.2e-16 |
| ∂_i Δ v^V_j Λ_{h,klm}  (+ i↔j) | -0.07291666666666592 | -7/96 | 7.5e-16 |
| ∂_i Δ v^V_j ∂_h∂_k g_lm  (+ i↔j) | 0.0156250000000001 | 1/64 | 1.0e-16 |
| v^V_i v^V_j Λ_{h,klm}  (+ i↔j) | -0.0833333333333334 | -1/12 | -6.9e-17 |

