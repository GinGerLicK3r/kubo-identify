| Target | Library cols | Method | Terms (pruned) | Validation (pruned) | Held-out max: pruned / primary / control | max dev p/q, q ≤ 4000 | Control Δ^±1 weight | LASSO supports along path |
|---|---|---|---|---|---|---|---|---|
| n0_xy_im | — | identically zero | 0 | — | — | — | — | — |
| n0_xx | 6 | discover_formula | 3 | 1.2e-15 | 1.7e-15 / 3.9e-15 / 4.4e-15 | 4.8e-15 | 1e-15 | 1, 2, 3, 5, 4, 5, 4 |
| n0_xy | 8 | discover_formula | 4 | 2.8e-15 | 4.7e-15 / 2.3e-15 / 6.5e-15 | 1.6e-15 | 1e-15 | 1, 2, 3, 4, 5, 4, 5, 7 |
| n0_yy | 6 | discover_formula | 3 | 1.3e-14 | 1.2e-14 / 3.0e-15 / 4.2e-15 | 2.5e-14 | 3e-15 | 1, 3, 4, 5, 4 |
| n1_xx | 10 | discover_formula | 4 | 2.2e-15 | 3.0e-15 / 3.0e-15 / 4.4e-15 | 6.7e-15 | 4e-15 | 1, 2, 3, 4, 5, 4, 5, 6 |
| n1_xy | 20 | discover_formula | 8 | 8.4e-15 | 8.4e-15 / 4.1e-15 / 3.6e-15 | 7.4e-15 | 2e-14 | 1, 3, 4, 5, 6, 7, 8, 9, 9, 10, 13, 13, 12, 11, 13, 14, 15, 16, 18 |
| n1_xy_im | 20 | discover_formula | 2 | 1.1e-15 | 1.3e-15 / 1.1e-15 / 8.1e-16 | 5.6e-16 | 9e-15 | 1, 2 |
| n1_yy | 20 | discover_formula | 4 | 2.2e-15 | 2.5e-15 / 3.7e-15 / 5.2e-15 | 3.3e-15 | 2e-14 | 1, 2, 3, 4, 7, 8, 10, 10, 12, 15 |
| n2_xx | 22 | discover_formula | 12 | 8.7e-15 | 9.5e-15 / 9.4e-15 / 1.8e-14 | 3.6e-14 | 8e-14 | 1, 2, 3, 5, 6, 7, 8, 9, 12, 13, 12, 14, 13, 14, 17, 18, 16, 18, 19, 20, 20, 21 |
| n2_xy | 50 | discover_formula | 22 | 5.5e-15 | 6.0e-15 / 6.4e-15 | 9.4e-15 | 6e-13 | 1, 2, 3, 4, 5, 7, 9, 11, 14, 14, 15, 17, 23, 22, 25, 24, 25, 29, 30, 32, 33, 33, 32, 35, 36, 40, 39, 39, 38, 42, 43, 42, 46, 45, 45, 45, 46 |
| n2_xy_im | 50 | discover_formula | 6 | 2.7e-15 | 1.9e-15 / 1.3e-14 / 2.4e-14 | 1.2e-15 | 1e-13 | 1, 2, 3, 4, 5, 5, 6, 11, 11, 10, 11, 12, 16, 19, 20, 21, 20, 24, 25, 26, 26, 25, 26, 28, 33, 35, 39, 40, 42 |
| n2_yy | 65 | discover_formula | 16 | 6.0e-15 | 5.1e-15 / 1.3e-14 | 9.1e-15 | 5e-13 | 2, 3, 4, 6, 8, 9, 12, 14, 15, 17, 19, 19, 19, 23, 26, 26, 29, 30, 32, 34, 34, 35, 35, 39, 41, 39, 40, 48, 49, 51, 52, 54, 53, 53, 60, 58, 62 |
| n3_xx | 40 | ols_prune | 19 | 1.3e-14 | 1.3e-14 / 1.3e-14 / 1.3e-14 | 2.3e-14 | 4e-12 | LASSO not used (fails KKT) |
| n3_xy | 110 | ols_prune | 44 | 5.7e-14 | 1.6e-14 / 1.6e-14 / 1.6e-14 | 8.9e-15 | 1e-10 | LASSO not used (fails KKT) |
| n3_xy_im | 110 | ols_prune | 24 | 3.0e-14 | 3.6e-14 / 3.6e-14 / 3.6e-14 | 2.8e-14 | 3e-11 | LASSO not used (fails KKT) |
| n3_yy | 168 | ols_prune | 32 | 1.2e-13 | 1.5e-14 / 1.5e-14 / 1.5e-14 | 1.6e-13 | 1e-09 | LASSO not used (fails KKT) |
| n4_xx | 74 | ols_prune | 39 | 2.5e-11 | 5.7e-11 / 5.7e-11 / 5.7e-11 | 5.7e-11 | 3e-11 | LASSO not used (fails KKT) |
| n4_xy | 225 | ols_prune | 90 | 6.4e-13 | 6.7e-13 / 6.7e-13 / 6.7e-13 | 2.9e-12 | 3e-09 | LASSO not used (fails KKT) |
| n4_xy_im | 225 | ols_prune | 53 | 9.3e-13 | 2.9e-12 / 2.9e-12 / 2.9e-12 | 8.0e-12 | 4e-09 | LASSO not used (fails KKT) |
| n4_yy | 390 | ols_prune | 76 | 1.2e-12 | 9.9e-13 / 9.9e-13 / 1.4e-11 | 1.6e-12 | 1e-07 | LASSO not used (fails KKT) |

| Laurent channel | assembled vs exact, max over 12 models (pruned / primary) |
|---|---|
| A,-2 | 0.0e+00 / 0.0e+00 |
| A,0 | 3.5e-13 / 3.6e-13 |
| A,2 | 7.2e-13 / 7.5e-13 |
| S,-1 | 7.8e-14 / 4.6e-14 |
| S,1 | 2.7e-13 / 1.6e-13 |
| xx,-1 | 8.2e-11 / 1.3e-10 |
| xx,1 | 2.2e-07 / 1.5e-07 |
| yy,-1 | 9.2e-15 / 3.5e-15 |
| yy,1 | 1.1e-14 / 8.4e-15 |
