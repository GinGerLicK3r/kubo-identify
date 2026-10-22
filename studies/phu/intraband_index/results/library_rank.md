# Phase 2b rank test of the index-form libraries

Source: `library_rank.py` → `results/library_rank.json`; rendered by `summarize_rank.py`.
Each column is (anti)symmetrized in ij ("− i↔j" for C1, C3; "+ i↔j" for C2, C4) and symmetrized over the
dummy indices h, k, l, m, which are contracted with q^h q^k ….

| Order | Columns | 3D rank | 3D gap | general | need Re[Q]/Im[Q] | 2D-only | kept (3D) | independent in 2D | 3D nullity n = 3 / n = 4 only |
|---|---|---|---|---|---|---|---|---|---|
| C0 | 6 | 6 | 6.7e-01 → — | 0 | 0 | 0 | 6 | 6 | 0 / 0 |
| C1 | 13 | 12 | 2.5e-01 → 9.1e-16 | 1 | 0 | 2 | 12 | 10 | 1 / 1 |
| C2 | 69 | 66 | 5.0e-03 → 9.3e-16 | 3 | 0 | 0 | 66 | 66 | 3 / 3 |
| C3 | 142 | 116 | 4.7e-04 → 1.2e-15 | 24 | 2 | 44 | 116 | 72 | 26 / 26 |
| C4 | 517 | 424 | 4.1e-05 → 7.3e-16 | 75 | 18 | 0 | 424 | 424 | 93 / 93 |

## C0

## C1

### General relations (hold in 2D and 3D, n = 3 and 4): 1

**Bianchi** (1)

- [Δ Δ ∂_i Ω_hj] = + 1/2 · [Δ Δ ∂_h Ω_ij]  <sub>fraction dev 1e-15, residual 2e-15</sub>

### Relations that hold in 2D only (not used to drop columns): 2

**2D only** (2)

- [Δ v^V_i Ω_hj] = + 1/2 · [Δ v^V_h Ω_ij]  <sub>fraction dev 3e-16, residual 7e-16</sub>
- [Δ ∂_i Δ Ω_hj] = + 1/2 · [Δ ∂_h Δ Ω_ij]  <sub>fraction dev 2e-16, residual 4e-16</sub>

## C2

### General relations (hold in 2D and 3D, n = 3 and 4): 3

**Λ̃ identity** (2)

- [Δ Δ Λ̃_{i,hkj}] = + 4 · [Δ Δ Ω_hi g_kj] − 1/3 · [Δ Δ ∂_h∂_i Ω_kj] − 2 · [Δ Δ ∂_h T_kij]  <sub>fraction dev 1e-14, residual 2e-15</sub>
- [Δ Δ Λ̃_{h,kij}] = − 4 · [Δ Δ Ω_hi g_kj] + 1/3 · [Δ Δ ∂_h∂_i Ω_kj] − 2 · [Δ Δ ∂_i T_hkj]  <sub>fraction dev 8e-15, residual 2e-15</sub>

**Λ antisym** (1)

- [Δ Δ Λ_{i,hkj}] = + 1 · [Δ Δ Λ_{h,kij}] + 1/2 · [Δ Δ ∂_h∂_k g_ij] − 1/2 · [Δ Δ ∂_i∂_j g_hk]  <sub>fraction dev 7e-15, residual 5e-15</sub>

## C3

### Relations that need Re[Q_{a,bcde}] or Im[Q_{a,bcde}] (pivot TENTATIVE, basis is your decision): 2

**rank-5** (2)

- [Δ Δ Im[Q_{i,hklj}]] = − 3 · [Δ Δ Ω_hi ∂_k g_lj] − 3/2 · [Δ Δ Ω_hi ∂_j g_kl] + 3/2 · [Δ Δ Ω_ij ∂_h g_kl] − 2 · [Δ Δ ∂_h Ω_ki g_lj] + 3/2 · [Δ Δ ∂_h Ω_ij g_kl] − 1/8 · [Δ Δ ∂_h∂_k∂_l Ω_ij] − 6 · [Δ Δ T_hki g_lj] − 3/2 · [Δ Δ ∂_h∂_i T_klj]  <sub>fraction dev 6e-13, residual 1e-14</sub>
- [Δ Δ Re[Q_{i,hklj}]] = − 1 · [Δ Δ ∂_i Λ_{h,klj}] − 1 · [Δ Δ ∂_h∂_k∂_i g_lj]  <sub>fraction dev 9e-15, residual 5e-15</sub>

### General relations (hold in 2D and 3D, n = 3 and 4): 24

**Λ̃ identity** (9)

- [Δ v^V_i Λ̃_{j,hkl}] = + 6 · [Δ v^V_i Ω_hj g_kl] − 1/2 · [Δ v^V_i ∂_h∂_k Ω_lj] − 3 · [Δ v^V_i ∂_h T_klj] + 1 · [Δ v^V_i ∂_j T_hkl]  <sub>fraction dev 1e-14, residual 3e-15</sub>
- [Δ v^V_i Λ̃_{h,klj}] = − 2 · [Δ v^V_i Ω_hj g_kl] + 1/6 · [Δ v^V_i ∂_h∂_k Ω_lj] − 1 · [Δ v^V_i ∂_h T_klj] − 1 · [Δ v^V_i ∂_j T_hkl]  <sub>fraction dev 5e-15, residual 3e-15</sub>
- [Δ v^V_h Λ̃_{i,klj}] = + 4 · [Δ v^V_h Ω_ki g_lj] − 2 · [Δ v^V_h Ω_ij g_kl] + 1/3 · [Δ v^V_h ∂_k∂_l Ω_ij] + 2 · [Δ v^V_h ∂_i T_klj]  <sub>fraction dev 1e-13, residual 2e-15</sub>
- [Δ ∂_i Δ Λ̃_{j,hkl}] = + 6 · [Δ ∂_i Δ Ω_hj g_kl] − 1/2 · [Δ ∂_i Δ ∂_h∂_k Ω_lj] − 3 · [Δ ∂_i Δ ∂_h T_klj] + 1 · [Δ ∂_i Δ ∂_j T_hkl]  <sub>fraction dev 1e-14, residual 1e-15</sub>
- [Δ ∂_i Δ Λ̃_{h,klj}] = − 2 · [Δ ∂_i Δ Ω_hj g_kl] + 1/6 · [Δ ∂_i Δ ∂_h∂_k Ω_lj] − 1 · [Δ ∂_i Δ ∂_h T_klj] − 1 · [Δ ∂_i Δ ∂_j T_hkl]  <sub>fraction dev 4e-15, residual 2e-15</sub>
- [Δ ∂_h Δ Λ̃_{i,klj}] = + 4 · [Δ ∂_h Δ Ω_ki g_lj] − 2 · [Δ ∂_h Δ Ω_ij g_kl] + 1/3 · [Δ ∂_h Δ ∂_k∂_l Ω_ij] + 2 · [Δ ∂_h Δ ∂_i T_klj]  <sub>fraction dev 2e-13, residual 3e-15</sub>
- [Δ Δ ∂_i Λ̃_{j,hkl}] = − 6 · [Δ Δ Ω_hi ∂_j g_kl] + 3 · [Δ Δ ∂_h Ω_ij g_kl] − 1/4 · [Δ Δ ∂_h∂_k∂_l Ω_ij] − 3 · [Δ Δ ∂_h∂_i T_klj]  <sub>fraction dev 1e-12, residual 3e-14</sub>
- [Δ Δ ∂_i Λ̃_{h,klj}] = + 2 · [Δ Δ Ω_hi ∂_j g_kl] − 1 · [Δ Δ ∂_h Ω_ij g_kl] + 1/12 · [Δ Δ ∂_h∂_k∂_l Ω_ij] − 1 · [Δ Δ ∂_h∂_i T_klj]  <sub>fraction dev 3e-13, residual 3e-14</sub>
- [Δ Δ ∂_h Λ̃_{i,klj}] = + 4 · [Δ Δ Ω_hi ∂_k g_lj] − 2 · [Δ Δ Ω_ij ∂_h g_kl] + 4 · [Δ Δ ∂_h Ω_ki g_lj] − 2 · [Δ Δ ∂_h Ω_ij g_kl] + 1/3 · [Δ Δ ∂_h∂_k∂_l Ω_ij] + 2 · [Δ Δ ∂_h∂_i T_klj]  <sub>fraction dev 8e-13, residual 2e-14</sub>

**Λ antisym** (6)

- [Δ Δ ∂_i Λ_{j,hkl}] = + 1 · [Δ Δ ∂_i Λ_{h,klj}] + 1 · [Δ Δ ∂_h∂_k∂_i g_lj]  <sub>fraction dev 7e-15, residual 5e-15</sub>
- [Δ v^V_i Λ_{j,hkl}] = + 1 · [Δ v^V_i Λ_{h,klj}] + 1 · [Δ v^V_i ∂_h∂_k g_lj] − 1 · [Δ v^V_i ∂_h∂_j g_kl]  <sub>fraction dev 3e-15, residual 1e-14</sub>
- [Δ v^V_h Λ_{i,klj}] = − 1 · [Δ v^V_h ∂_k∂_i g_lj]  <sub>fraction dev 4e-15, residual 4e-15</sub>
- [Δ ∂_i Δ Λ_{j,hkl}] = + 1 · [Δ ∂_i Δ Λ_{h,klj}] + 1 · [Δ ∂_i Δ ∂_h∂_k g_lj] − 1 · [Δ ∂_i Δ ∂_h∂_j g_kl]  <sub>fraction dev 2e-15, residual 1e-15</sub>
- [Δ ∂_h Δ Λ_{i,klj}] = − 1 · [Δ ∂_h Δ ∂_k∂_i g_lj]  <sub>fraction dev 7e-16, residual 7e-16</sub>
- [Δ Δ ∂_h Λ_{i,klj}] = − 1 · [Δ Δ ∂_h∂_k∂_i g_lj]  <sub>fraction dev 4e-15, residual 4e-15</sub>

**Bianchi** (9)

- [Δ Δ ∂_i Ω_hj g_kl] = + 1/2 · [Δ Δ ∂_h Ω_ij g_kl]  <sub>fraction dev 4e-15, residual 8e-15</sub>
- [v^V_h v^V_k ∂_i Ω_lj] = + 1/2 · [v^V_h v^V_k ∂_l Ω_ij]  <sub>fraction dev 1e-15, residual 2e-15</sub>
- [∂_h Δ v^V_k ∂_i Ω_lj] = + 1/2 · [∂_h Δ v^V_k ∂_l Ω_ij]  <sub>fraction dev 1e-15, residual 2e-15</sub>
- [∂_h Δ ∂_k Δ ∂_i Ω_lj] = + 1/2 · [∂_h Δ ∂_k Δ ∂_l Ω_ij]  <sub>fraction dev 3e-16, residual 7e-16</sub>
- [Δ ∂_h v^V_k ∂_i Ω_lj] = + 1/2 · [Δ ∂_h v^V_k ∂_l Ω_ij]  <sub>fraction dev 3e-16, residual 7e-16</sub>
- [Δ v^V_h ∂_k∂_i Ω_lj] = + 1/2 · [Δ v^V_h ∂_k∂_l Ω_ij]  <sub>fraction dev 2e-16, residual 5e-16</sub>
- [Δ ∂_h∂_k Δ ∂_i Ω_lj] = + 1/2 · [Δ ∂_h∂_k Δ ∂_l Ω_ij]  <sub>fraction dev 6e-16, residual 1e-15</sub>
- [Δ ∂_h Δ ∂_k∂_i Ω_lj] = + 1/2 · [Δ ∂_h Δ ∂_k∂_l Ω_ij]  <sub>fraction dev 7e-16, residual 1e-15</sub>
- [Δ Δ ∂_h∂_k∂_i Ω_lj] = + 1/2 · [Δ Δ ∂_h∂_k∂_l Ω_ij]  <sub>fraction dev 6e-16, residual 1e-15</sub>

### Relations that hold in 2D only (not used to drop columns): 44

**2D only** (44)

- [Δ Δ Ω_hi ∂_k Ω_lj] = 0 (identically zero in 2D)  <sub>fraction dev 0e+00, residual 0e+00</sub>
- [Δ v^V_i Ω_hj g_kl] = − 1 · [Δ v^V_h Ω_ki g_lj]  <sub>fraction dev 7e-16, residual 6e-16</sub>
- [Δ v^V_h Ω_ij g_kl] = − 2 · [Δ v^V_h Ω_ki g_lj]  <sub>fraction dev 1e-15, residual 7e-16</sub>
- [Δ ∂_i Δ Ω_hj g_kl] = − 1 · [Δ ∂_h Δ Ω_ki g_lj]  <sub>fraction dev 2e-16, residual 2e-16</sub>
- [Δ ∂_h Δ Ω_ij g_kl] = − 2 · [Δ ∂_h Δ Ω_ki g_lj]  <sub>fraction dev 2e-15, residual 1e-15</sub>
- [Δ Δ g_hi ∂_j g_kl] = − 1 · [Δ Δ g_hk ∂_i g_lj] + 1 · [Δ Δ g_hi ∂_k g_lj]  <sub>fraction dev 1e-13, residual 2e-14</sub>
- [Δ Δ ∂_h Ω_ij g_kl] = − 2 · [Δ Δ ∂_h Ω_ki g_lj]  <sub>fraction dev 3e-14, residual 1e-14</sub>
- [Δ Δ Ω_ij ∂_h g_kl] = − 2 · [Δ Δ Ω_hi ∂_k g_lj]  <sub>fraction dev 2e-13, residual 9e-14</sub>
- [Δ Δ Ω_ij T_hkl] = − 2 · [Δ Δ Ω_hi T_klj]  <sub>fraction dev 3e-15, residual 1e-15</sub>
- [Δ Δ Ω_hi ∂_j g_kl] = + 1 · [Δ Δ Ω_hi ∂_k g_lj]  <sub>fraction dev 5e-14, residual 5e-14</sub>
- [v^V_i ∂_h v^V_j g_kl] = − 1 · [v^V_h ∂_k v^V_i g_lj] + 1 · [v^V_i ∂_h v^V_k g_lj]  <sub>fraction dev 1e-14, residual 8e-15</sub>
- [v^V_i ∂_h v^V_k Ω_lj] = + 1/2 · [v^V_h ∂_k v^V_l Ω_ij]  <sub>fraction dev 3e-15, residual 7e-15</sub>
- [v^V_h ∂_k v^V_i Ω_lj] = + 1/2 · [v^V_h ∂_k v^V_l Ω_ij]  <sub>fraction dev 7e-16, residual 1e-15</sub>
- [v^V_h v^V_i ∂_j g_kl] = − 1 · [v^V_h v^V_k ∂_i g_lj] + 1 · [v^V_h v^V_i ∂_k g_lj]  <sub>fraction dev 4e-15, residual 5e-15</sub>
- [v^V_h v^V_i ∂_k Ω_lj] = + 1/2 · [v^V_h v^V_k ∂_l Ω_ij]  <sub>fraction dev 7e-16, residual 1e-15</sub>
- [∂_h∂_i Δ v^V_j g_kl] = − 1 · [∂_h∂_k Δ v^V_i g_lj] + 1 · [∂_h∂_i Δ v^V_k g_lj]  <sub>fraction dev 1e-14, residual 8e-15</sub>
- [∂_h∂_i Δ v^V_k Ω_lj] = + 1/2 · [∂_h∂_k Δ v^V_l Ω_ij]  <sub>fraction dev 3e-16, residual 6e-16</sub>
- [∂_h∂_k Δ v^V_i Ω_lj] = + 1/2 · [∂_h∂_k Δ v^V_l Ω_ij]  <sub>fraction dev 5e-16, residual 1e-15</sub>
- [∂_i Δ ∂_h v^V_j g_kl] = − 1 · [∂_h Δ ∂_k v^V_i g_lj] + 1 · [∂_i Δ ∂_h v^V_k g_lj]  <sub>fraction dev 1e-15, residual 1e-15</sub>
- [∂_i Δ ∂_h v^V_k Ω_lj] = + 1/2 · [∂_h Δ ∂_k v^V_l Ω_ij]  <sub>fraction dev 3e-15, residual 6e-15</sub>
- [∂_i Δ v^V_j ∂_h g_kl] = − 1 · [∂_h Δ v^V_i ∂_k g_lj] + 1 · [∂_i Δ v^V_h ∂_k g_lj]  <sub>fraction dev 9e-15, residual 8e-15</sub>
- [∂_i Δ v^V_j T_hkl] = − 1 · [∂_h Δ v^V_i T_klj] + 1 · [∂_i Δ v^V_h T_klj]  <sub>fraction dev 1e-14, residual 1e-14</sub>
- [∂_i Δ v^V_h ∂_j g_kl] = − 1 · [∂_h Δ v^V_k ∂_i g_lj] + 1 · [∂_i Δ v^V_h ∂_k g_lj]  <sub>fraction dev 1e-14, residual 7e-15</sub>
- [∂_i Δ v^V_h ∂_k Ω_lj] = + 1/2 · [∂_h Δ v^V_k ∂_l Ω_ij]  <sub>fraction dev 3e-15, residual 6e-15</sub>
- [∂_i Δ ∂_h∂_j Δ g_kl] = − 1 · [∂_h Δ ∂_k∂_i Δ g_lj] + 1 · [∂_i Δ ∂_h∂_k Δ g_lj]  <sub>fraction dev 5e-15, residual 4e-15</sub>
- [∂_i Δ ∂_h∂_k Δ Ω_lj] = + 1/2 · [∂_h Δ ∂_k∂_l Δ Ω_ij]  <sub>fraction dev 2e-15, residual 5e-15</sub>
- [∂_h Δ ∂_k v^V_i Ω_lj] = + 1/2 · [∂_h Δ ∂_k v^V_l Ω_ij]  <sub>fraction dev 4e-15, residual 8e-15</sub>
- [∂_h Δ v^V_i ∂_j g_kl] = − 1 · [∂_h Δ v^V_k ∂_i g_lj] + 1 · [∂_h Δ v^V_i ∂_k g_lj]  <sub>fraction dev 2e-14, residual 5e-15</sub>
- [∂_h Δ v^V_i ∂_k Ω_lj] = + 1/2 · [∂_h Δ v^V_k ∂_l Ω_ij]  <sub>fraction dev 8e-16, residual 1e-15</sub>
- [∂_h Δ ∂_k∂_i Δ Ω_lj] = + 1/2 · [∂_h Δ ∂_k∂_l Δ Ω_ij]  <sub>fraction dev 3e-14, residual 5e-14</sub>
- [∂_h Δ ∂_i Δ ∂_j g_kl] = − 1 · [∂_h Δ ∂_k Δ ∂_i g_lj] + 1 · [∂_h Δ ∂_i Δ ∂_k g_lj]  <sub>fraction dev 1e-14, residual 1e-14</sub>
- [∂_h Δ ∂_i Δ ∂_k Ω_lj] = + 1/2 · [∂_h Δ ∂_k Δ ∂_l Ω_ij]  <sub>fraction dev 1e-16, residual 2e-16</sub>
- [Δ ∂_h∂_k v^V_i Ω_lj] = + 1/2 · [Δ ∂_h∂_k v^V_l Ω_ij]  <sub>fraction dev 8e-15, residual 2e-14</sub>
- [Δ ∂_h v^V_i ∂_j g_kl] = − 1 · [Δ ∂_h v^V_k ∂_i g_lj] + 1 · [Δ ∂_h v^V_i ∂_k g_lj]  <sub>fraction dev 4e-15, residual 2e-15</sub>
- [Δ ∂_h v^V_i ∂_k Ω_lj] = + 1/2 · [Δ ∂_h v^V_k ∂_l Ω_ij]  <sub>fraction dev 3e-15, residual 6e-15</sub>
- [Δ v^V_i ∂_h∂_j g_kl] = − 1 · [Δ v^V_h ∂_k∂_i g_lj] + 1 · [Δ v^V_i ∂_h∂_k g_lj]  <sub>fraction dev 9e-15, residual 2e-15</sub>
- [Δ v^V_i ∂_j T_hkl] = − 1 · [Δ v^V_h ∂_i T_klj] + 1 · [Δ v^V_i ∂_h T_klj]  <sub>fraction dev 2e-14, residual 2e-14</sub>
- [Δ v^V_i ∂_h∂_k Ω_lj] = + 1/2 · [Δ v^V_h ∂_k∂_l Ω_ij]  <sub>fraction dev 1e-15, residual 2e-15</sub>
- [Δ ∂_h∂_k∂_i Δ Ω_lj] = + 1/2 · [Δ ∂_h∂_k∂_l Δ Ω_ij]  <sub>fraction dev 7e-15, residual 1e-14</sub>
- [Δ ∂_h∂_i Δ ∂_j g_kl] = − 1 · [Δ ∂_h∂_k Δ ∂_i g_lj] + 1 · [Δ ∂_h∂_i Δ ∂_k g_lj]  <sub>fraction dev 1e-15, residual 1e-15</sub>
- [Δ ∂_h∂_i Δ ∂_k Ω_lj] = + 1/2 · [Δ ∂_h∂_k Δ ∂_l Ω_ij]  <sub>fraction dev 1e-15, residual 2e-15</sub>
- [Δ ∂_i Δ ∂_h∂_j g_kl] = − 1 · [Δ ∂_h Δ ∂_k∂_i g_lj] + 1 · [Δ ∂_i Δ ∂_h∂_k g_lj]  <sub>fraction dev 1e-14, residual 1e-14</sub>
- [Δ ∂_i Δ ∂_j T_hkl] = − 1 · [Δ ∂_h Δ ∂_i T_klj] + 1 · [Δ ∂_i Δ ∂_h T_klj]  <sub>fraction dev 7e-15, residual 7e-15</sub>
- [Δ ∂_i Δ ∂_h∂_k Ω_lj] = + 1/2 · [Δ ∂_h Δ ∂_k∂_l Ω_ij]  <sub>fraction dev 9e-16, residual 2e-15</sub>

## C4

### Relations that need Re[Q_{a,bcde}] or Im[Q_{a,bcde}] (pivot TENTATIVE, basis is your decision): 18

**rank-5** (18)

- [Δ ∂_i Δ Im[Q_{j,hklm}]] = + 1 · [Δ ∂_i Δ Im[Q_{h,klmj}]] − 15/2 · [Δ ∂_i Δ Ω_hj ∂_k g_lm] − 5 · [Δ ∂_i Δ ∂_h Ω_kj g_lm] + 1/4 · [Δ ∂_i Δ ∂_h∂_k∂_l Ω_mj] + 6 · [Δ ∂_i Δ T_hkl g_mj] − 6 · [Δ ∂_i Δ T_hkj g_lm] + 3/2 · [Δ ∂_i Δ ∂_h∂_k T_lmj] − 3/2 · [Δ ∂_i Δ ∂_h∂_j T_klm]  <sub>fraction dev 5e-14, residual 5e-15</sub>
- [Δ ∂_h Δ Im[Q_{i,klmj}]] = + 1 · [Δ ∂_h Δ Im[Q_{k,lmij}]] − 5 · [Δ ∂_h Δ Ω_ki ∂_l g_mj] − 5/2 · [Δ ∂_h Δ Ω_ki ∂_j g_lm] − 10/3 · [Δ ∂_h Δ ∂_k Ω_li g_mj] − 5/3 · [Δ ∂_h Δ ∂_i Ω_kj g_lm] + 1/4 · [Δ ∂_h Δ ∂_k∂_l∂_i Ω_mj] + 2 · [Δ ∂_h Δ T_klm g_ij] + 2 · [Δ ∂_h Δ T_kli g_mj] − 4 · [Δ ∂_h Δ T_kij g_lm] + 1 · [Δ ∂_h Δ ∂_k∂_l T_mij] − 1/2 · [Δ ∂_h Δ ∂_k∂_i T_lmj] − 1/2 · [Δ ∂_h Δ ∂_i∂_j T_klm]  <sub>fraction dev 2e-13, residual 9e-15</sub>
- [Δ v^V_i Im[Q_{j,hklm}]] = + 1 · [Δ v^V_i Im[Q_{h,klmj}]] − 15/2 · [Δ v^V_i Ω_hj ∂_k g_lm] − 5 · [Δ v^V_i ∂_h Ω_kj g_lm] + 1/4 · [Δ v^V_i ∂_h∂_k∂_l Ω_mj] + 6 · [Δ v^V_i T_hkl g_mj] − 6 · [Δ v^V_i T_hkj g_lm] + 3/2 · [Δ v^V_i ∂_h∂_k T_lmj] − 3/2 · [Δ v^V_i ∂_h∂_j T_klm]  <sub>fraction dev 7e-13, residual 2e-15</sub>
- [Δ v^V_h Im[Q_{i,klmj}]] = + 1 · [Δ v^V_h Im[Q_{k,lmij}]] − 5 · [Δ v^V_h Ω_ki ∂_l g_mj] − 5/2 · [Δ v^V_h Ω_ki ∂_j g_lm] − 10/3 · [Δ v^V_h ∂_k Ω_li g_mj] − 5/3 · [Δ v^V_h ∂_i Ω_kj g_lm] + 1/4 · [Δ v^V_h ∂_k∂_l∂_i Ω_mj] + 2 · [Δ v^V_h T_klm g_ij] + 2 · [Δ v^V_h T_kli g_mj] − 4 · [Δ v^V_h T_kij g_lm] + 1 · [Δ v^V_h ∂_k∂_l T_mij] − 1/2 · [Δ v^V_h ∂_k∂_i T_lmj] − 1/2 · [Δ v^V_h ∂_i∂_j T_klm]  <sub>fraction dev 5e-13, residual 2e-14</sub>
- [Δ ∂_h Δ Re[Q_{i,klmj}]] = + 3/2 · [Δ ∂_h Δ ∂_k Λ_{l,mij}] + 1/2 · [Δ ∂_h Δ ∂_k∂_l∂_m g_ij] − 3/4 · [Δ ∂_h Δ ∂_k∂_i∂_j g_lm]  <sub>fraction dev 9e-15, residual 1e-14</sub>
- [Δ ∂_h Δ Re[Q_{k,lmij}]] = + 1/2 · [Δ ∂_h Δ ∂_k Λ_{l,mij}] + 1 · [Δ ∂_h Δ ∂_i Λ_{k,lmj}] − 1/4 · [Δ ∂_h Δ ∂_k∂_i∂_j g_lm]  <sub>fraction dev 7e-15, residual 8e-15</sub>
- [Δ ∂_i Δ Re[Q_{j,hklm}]] = + 2 · [Δ ∂_i Δ ∂_h Λ_{k,lmj}] − 1/2 · [Δ ∂_i Δ ∂_j Λ_{h,klm}] + 1 · [Δ ∂_i Δ ∂_h∂_k∂_l g_mj] − 5/4 · [Δ ∂_i Δ ∂_h∂_k∂_j g_lm]  <sub>fraction dev 3e-14, residual 8e-15</sub>
- [Δ ∂_i Δ Re[Q_{h,klmj}]] = + 1 · [Δ ∂_i Δ ∂_h Λ_{k,lmj}] + 1/2 · [Δ ∂_i Δ ∂_j Λ_{h,klm}] − 1/4 · [Δ ∂_i Δ ∂_h∂_k∂_j g_lm]  <sub>fraction dev 1e-14, residual 4e-15</sub>
- [Δ v^V_h Re[Q_{i,klmj}]] = + 3/2 · [Δ v^V_h ∂_k Λ_{l,mij}] + 1/2 · [Δ v^V_h ∂_k∂_l∂_m g_ij] − 3/4 · [Δ v^V_h ∂_k∂_i∂_j g_lm]  <sub>fraction dev 3e-14, residual 3e-14</sub>
- [Δ v^V_h Re[Q_{k,lmij}]] = + 1/2 · [Δ v^V_h ∂_k Λ_{l,mij}] + 1 · [Δ v^V_h ∂_i Λ_{k,lmj}] − 1/4 · [Δ v^V_h ∂_k∂_i∂_j g_lm]  <sub>fraction dev 2e-14, residual 8e-15</sub>
- [Δ v^V_i Re[Q_{j,hklm}]] = + 2 · [Δ v^V_i ∂_h Λ_{k,lmj}] − 1/2 · [Δ v^V_i ∂_j Λ_{h,klm}] + 1 · [Δ v^V_i ∂_h∂_k∂_l g_mj] − 5/4 · [Δ v^V_i ∂_h∂_k∂_j g_lm]  <sub>fraction dev 3e-14, residual 2e-14</sub>
- [Δ Δ ∂_i Im[Q_{j,hklm}]] = + 1 · [Δ Δ ∂_i Im[Q_{h,klmj}]] − 15/2 · [Δ Δ Ω_hi ∂_k∂_j g_lm] − 5 · [Δ Δ ∂_h Ω_ki ∂_j g_lm] − 15/2 · [Δ Δ ∂_i Ω_hj ∂_k g_lm] − 5 · [Δ Δ ∂_h∂_i Ω_kj g_lm] + 1/4 · [Δ Δ ∂_h∂_k∂_l∂_i Ω_mj] + 6 · [Δ Δ T_hkl ∂_i g_mj] − 6 · [Δ Δ T_hki ∂_j g_lm] + 6 · [Δ Δ ∂_i T_hkl g_mj] − 6 · [Δ Δ ∂_i T_hkj g_lm] + 3/2 · [Δ Δ ∂_h∂_k∂_i T_lmj] − 3/2 · [Δ Δ ∂_h∂_i∂_j T_klm]  <sub>fraction dev 2e-12, residual 3e-13</sub>
- [Δ v^V_i Re[Q_{h,klmj}]] = + 1 · [Δ v^V_i ∂_h Λ_{k,lmj}] + 1/2 · [Δ v^V_i ∂_j Λ_{h,klm}] − 1/4 · [Δ v^V_i ∂_h∂_k∂_j g_lm]  <sub>fraction dev 7e-15, residual 7e-15</sub>
- [Δ Δ ∂_h Im[Q_{i,klmj}]] = + 1 · [Δ Δ ∂_h Im[Q_{k,lmij}]] − 5 · [Δ Δ Ω_hi ∂_k∂_l g_mj] − 5/2 · [Δ Δ Ω_hi ∂_k∂_j g_lm] − 25/3 · [Δ Δ ∂_h Ω_ki ∂_l g_mj] − 5/2 · [Δ Δ ∂_h Ω_ki ∂_j g_lm] − 5/3 · [Δ Δ ∂_i Ω_hj ∂_k g_lm] − 10/3 · [Δ Δ ∂_h∂_k Ω_li g_mj] − 5/3 · [Δ Δ ∂_h∂_i Ω_kj g_lm] + 1/4 · [Δ Δ ∂_h∂_k∂_l∂_i Ω_mj] + 2 · [Δ Δ T_hkl ∂_m g_ij] + 2 · [Δ Δ T_hki ∂_l g_mj] − 4 · [Δ Δ T_hij ∂_k g_lm] + 2 · [Δ Δ ∂_h T_klm g_ij] + 2 · [Δ Δ ∂_h T_kli g_mj] − 4 · [Δ Δ ∂_h T_kij g_lm] + 1 · [Δ Δ ∂_h∂_k∂_l T_mij] − 1/2 · [Δ Δ ∂_h∂_k∂_i T_lmj] − 1/2 · [Δ Δ ∂_h∂_i∂_j T_klm]  <sub>fraction dev 1e-11, residual 4e-13</sub>
- [Δ Δ ∂_i Re[Q_{j,hklm}]] = + 2 · [Δ Δ ∂_h∂_i Λ_{k,lmj}] − 1/2 · [Δ Δ ∂_i∂_j Λ_{h,klm}] + 1 · [Δ Δ ∂_h∂_k∂_l∂_i g_mj] − 5/4 · [Δ Δ ∂_h∂_k∂_i∂_j g_lm]  <sub>fraction dev 1e-13, residual 4e-14</sub>
- [Δ Δ ∂_i Re[Q_{h,klmj}]] = + 1 · [Δ Δ ∂_h∂_i Λ_{k,lmj}] + 1/2 · [Δ Δ ∂_i∂_j Λ_{h,klm}] − 1/4 · [Δ Δ ∂_h∂_k∂_i∂_j g_lm]  <sub>fraction dev 3e-13, residual 4e-13</sub>
- [Δ Δ ∂_h Re[Q_{i,klmj}]] = + 3/2 · [Δ Δ ∂_h∂_k Λ_{l,mij}] + 1/2 · [Δ Δ ∂_h∂_k∂_l∂_m g_ij] − 3/4 · [Δ Δ ∂_h∂_k∂_i∂_j g_lm]  <sub>fraction dev 2e-13, residual 4e-13</sub>
- [Δ Δ ∂_h Re[Q_{k,lmij}]] = + 1/2 · [Δ Δ ∂_h∂_k Λ_{l,mij}] + 1 · [Δ Δ ∂_h∂_i Λ_{k,lmj}] − 1/4 · [Δ Δ ∂_h∂_k∂_i∂_j g_lm]  <sub>fraction dev 4e-13, residual 9e-13</sub>

### General relations (hold in 2D and 3D, n = 3 and 4): 75

**Λ̃ identity** (53)

- [v^V_i v^V_j Λ̃_{h,klm}] = − 2 · [v^V_i v^V_j ∂_h T_klm]  <sub>fraction dev 4e-16, residual 2e-15</sub>
- [v^V_h v^V_i Λ̃_{j,klm}] = + 6 · [v^V_h v^V_i Ω_kj g_lm] − 1/2 · [v^V_h v^V_i ∂_k∂_l Ω_mj] − 3 · [v^V_h v^V_i ∂_k T_lmj] + 1 · [v^V_h v^V_i ∂_j T_klm]  <sub>fraction dev 2e-14, residual 4e-15</sub>
- [v^V_h v^V_i Λ̃_{k,lmj}] = − 2 · [v^V_h v^V_i Ω_kj g_lm] + 1/6 · [v^V_h v^V_i ∂_k∂_l Ω_mj] − 1 · [v^V_h v^V_i ∂_k T_lmj] − 1 · [v^V_h v^V_i ∂_j T_klm]  <sub>fraction dev 4e-16, residual 1e-15</sub>
- [v^V_h v^V_k Λ̃_{i,lmj}] = + 4 · [v^V_h v^V_k Ω_li g_mj] − 1/3 · [v^V_h v^V_k ∂_l∂_i Ω_mj] − 2 · [v^V_h v^V_k ∂_l T_mij]  <sub>fraction dev 1e-14, residual 2e-15</sub>
- [v^V_h v^V_k Λ̃_{l,mij}] = − 4 · [v^V_h v^V_k Ω_li g_mj] + 1/3 · [v^V_h v^V_k ∂_l∂_i Ω_mj] − 2 · [v^V_h v^V_k ∂_i T_lmj]  <sub>fraction dev 3e-14, residual 4e-15</sub>
- [∂_i Δ v^V_j Λ̃_{h,klm}] = − 2 · [∂_i Δ v^V_j ∂_h T_klm]  <sub>fraction dev 7e-15, residual 4e-15</sub>
- [∂_i Δ v^V_h Λ̃_{j,klm}] = + 6 · [∂_i Δ v^V_h Ω_kj g_lm] − 1/2 · [∂_i Δ v^V_h ∂_k∂_l Ω_mj] − 3 · [∂_i Δ v^V_h ∂_k T_lmj] + 1 · [∂_i Δ v^V_h ∂_j T_klm]  <sub>fraction dev 2e-14, residual 2e-15</sub>
- [∂_i Δ v^V_h Λ̃_{k,lmj}] = − 2 · [∂_i Δ v^V_h Ω_kj g_lm] + 1/6 · [∂_i Δ v^V_h ∂_k∂_l Ω_mj] − 1 · [∂_i Δ v^V_h ∂_k T_lmj] − 1 · [∂_i Δ v^V_h ∂_j T_klm]  <sub>fraction dev 7e-15, residual 5e-15</sub>
- [∂_i Δ ∂_j Δ Λ̃_{h,klm}] = − 2 · [∂_i Δ ∂_j Δ ∂_h T_klm]  <sub>fraction dev 8e-15, residual 4e-15</sub>
- [∂_h Δ v^V_i Λ̃_{j,klm}] = + 6 · [∂_h Δ v^V_i Ω_kj g_lm] − 1/2 · [∂_h Δ v^V_i ∂_k∂_l Ω_mj] − 3 · [∂_h Δ v^V_i ∂_k T_lmj] + 1 · [∂_h Δ v^V_i ∂_j T_klm]  <sub>fraction dev 4e-14, residual 3e-15</sub>
- [∂_h Δ v^V_i Λ̃_{k,lmj}] = − 2 · [∂_h Δ v^V_i Ω_kj g_lm] + 1/6 · [∂_h Δ v^V_i ∂_k∂_l Ω_mj] − 1 · [∂_h Δ v^V_i ∂_k T_lmj] − 1 · [∂_h Δ v^V_i ∂_j T_klm]  <sub>fraction dev 1e-14, residual 3e-15</sub>
- [∂_h Δ v^V_k Λ̃_{i,lmj}] = + 4 · [∂_h Δ v^V_k Ω_li g_mj] − 1/3 · [∂_h Δ v^V_k ∂_l∂_i Ω_mj] − 2 · [∂_h Δ v^V_k ∂_l T_mij]  <sub>fraction dev 1e-14, residual 2e-15</sub>
- [∂_h Δ v^V_k Λ̃_{l,mij}] = − 4 · [∂_h Δ v^V_k Ω_li g_mj] + 1/3 · [∂_h Δ v^V_k ∂_l∂_i Ω_mj] − 2 · [∂_h Δ v^V_k ∂_i T_lmj]  <sub>fraction dev 6e-15, residual 2e-15</sub>
- [∂_h Δ ∂_i Δ Λ̃_{j,klm}] = + 6 · [∂_h Δ ∂_i Δ Ω_kj g_lm] − 1/2 · [∂_h Δ ∂_i Δ ∂_k∂_l Ω_mj] − 3 · [∂_h Δ ∂_i Δ ∂_k T_lmj] + 1 · [∂_h Δ ∂_i Δ ∂_j T_klm]  <sub>fraction dev 2e-14, residual 2e-15</sub>
- [∂_h Δ ∂_i Δ Λ̃_{k,lmj}] = − 2 · [∂_h Δ ∂_i Δ Ω_kj g_lm] + 1/6 · [∂_h Δ ∂_i Δ ∂_k∂_l Ω_mj] − 1 · [∂_h Δ ∂_i Δ ∂_k T_lmj] − 1 · [∂_h Δ ∂_i Δ ∂_j T_klm]  <sub>fraction dev 5e-15, residual 3e-15</sub>
- [∂_h Δ ∂_k Δ Λ̃_{i,lmj}] = + 4 · [∂_h Δ ∂_k Δ Ω_li g_mj] − 1/3 · [∂_h Δ ∂_k Δ ∂_l∂_i Ω_mj] − 2 · [∂_h Δ ∂_k Δ ∂_l T_mij]  <sub>fraction dev 8e-15, residual 2e-15</sub>
- [∂_h Δ ∂_k Δ Λ̃_{l,mij}] = − 4 · [∂_h Δ ∂_k Δ Ω_li g_mj] + 1/3 · [∂_h Δ ∂_k Δ ∂_l∂_i Ω_mj] − 2 · [∂_h Δ ∂_k Δ ∂_i T_lmj]  <sub>fraction dev 5e-15, residual 2e-15</sub>
- [Δ ∂_i v^V_j Λ̃_{h,klm}] = − 2 · [Δ ∂_i v^V_j ∂_h T_klm]  <sub>fraction dev 1e-14, residual 5e-15</sub>
- [Δ ∂_h v^V_i Λ̃_{j,klm}] = + 6 · [Δ ∂_h v^V_i Ω_kj g_lm] − 1/2 · [Δ ∂_h v^V_i ∂_k∂_l Ω_mj] − 3 · [Δ ∂_h v^V_i ∂_k T_lmj] + 1 · [Δ ∂_h v^V_i ∂_j T_klm]  <sub>fraction dev 3e-14, residual 2e-15</sub>
- [Δ ∂_h v^V_i Λ̃_{k,lmj}] = − 2 · [Δ ∂_h v^V_i Ω_kj g_lm] + 1/6 · [Δ ∂_h v^V_i ∂_k∂_l Ω_mj] − 1 · [Δ ∂_h v^V_i ∂_k T_lmj] − 1 · [Δ ∂_h v^V_i ∂_j T_klm]  <sub>fraction dev 4e-15, residual 4e-15</sub>
- [Δ ∂_h v^V_k Λ̃_{i,lmj}] = + 4 · [Δ ∂_h v^V_k Ω_li g_mj] − 1/3 · [Δ ∂_h v^V_k ∂_l∂_i Ω_mj] − 2 · [Δ ∂_h v^V_k ∂_l T_mij]  <sub>fraction dev 6e-15, residual 1e-15</sub>
- [Δ ∂_h v^V_k Λ̃_{l,mij}] = − 4 · [Δ ∂_h v^V_k Ω_li g_mj] + 1/3 · [Δ ∂_h v^V_k ∂_l∂_i Ω_mj] − 2 · [Δ ∂_h v^V_k ∂_i T_lmj]  <sub>fraction dev 2e-14, residual 2e-15</sub>
- [Δ v^V_i ∂_j Λ̃_{h,klm}] = − 2 · [Δ v^V_i ∂_h∂_j T_klm]  <sub>fraction dev 4e-15, residual 6e-15</sub>
- [Δ v^V_i ∂_h Λ̃_{j,klm}] = + 6 · [Δ v^V_i Ω_hj ∂_k g_lm] + 6 · [Δ v^V_i ∂_h Ω_kj g_lm] − 1/2 · [Δ v^V_i ∂_h∂_k∂_l Ω_mj] − 3 · [Δ v^V_i ∂_h∂_k T_lmj] + 1 · [Δ v^V_i ∂_h∂_j T_klm]  <sub>fraction dev 1e-13, residual 3e-15</sub>
- [Δ v^V_i ∂_h Λ̃_{k,lmj}] = − 2 · [Δ v^V_i Ω_hj ∂_k g_lm] − 2 · [Δ v^V_i ∂_h Ω_kj g_lm] + 1/6 · [Δ v^V_i ∂_h∂_k∂_l Ω_mj] − 1 · [Δ v^V_i ∂_h∂_k T_lmj] − 1 · [Δ v^V_i ∂_h∂_j T_klm]  <sub>fraction dev 2e-14, residual 3e-15</sub>
- [Δ v^V_h ∂_i Λ̃_{j,klm}] = + 6 · [Δ v^V_h Ω_ki ∂_j g_lm] + 6 · [Δ v^V_h ∂_i Ω_kj g_lm] − 1/2 · [Δ v^V_h ∂_k∂_l∂_i Ω_mj] − 3 · [Δ v^V_h ∂_k∂_i T_lmj] + 1 · [Δ v^V_h ∂_i∂_j T_klm]  <sub>fraction dev 2e-13, residual 1e-14</sub>
- [Δ v^V_h ∂_i Λ̃_{k,lmj}] = − 2 · [Δ v^V_h Ω_ki ∂_j g_lm] − 2 · [Δ v^V_h ∂_i Ω_kj g_lm] + 1/6 · [Δ v^V_h ∂_k∂_l∂_i Ω_mj] − 1 · [Δ v^V_h ∂_k∂_i T_lmj] − 1 · [Δ v^V_h ∂_i∂_j T_klm]  <sub>fraction dev 1e-13, residual 1e-14</sub>
- [Δ v^V_h ∂_k Λ̃_{i,lmj}] = + 4 · [Δ v^V_h Ω_ki ∂_l g_mj] + 4 · [Δ v^V_h ∂_k Ω_li g_mj] − 1/3 · [Δ v^V_h ∂_k∂_l∂_i Ω_mj] − 2 · [Δ v^V_h ∂_k∂_l T_mij]  <sub>fraction dev 1e-13, residual 5e-15</sub>
- [Δ v^V_h ∂_k Λ̃_{l,mij}] = − 4 · [Δ v^V_h Ω_ki ∂_l g_mj] − 4 · [Δ v^V_h ∂_k Ω_li g_mj] + 1/3 · [Δ v^V_h ∂_k∂_l∂_i Ω_mj] − 2 · [Δ v^V_h ∂_k∂_i T_lmj]  <sub>fraction dev 1e-13, residual 8e-15</sub>
- [Δ ∂_i∂_j Δ Λ̃_{h,klm}] = − 2 · [Δ ∂_i∂_j Δ ∂_h T_klm]  <sub>fraction dev 0e+00, residual 2e-15</sub>
- [Δ ∂_h∂_i Δ Λ̃_{j,klm}] = + 6 · [Δ ∂_h∂_i Δ Ω_kj g_lm] − 1/2 · [Δ ∂_h∂_i Δ ∂_k∂_l Ω_mj] − 3 · [Δ ∂_h∂_i Δ ∂_k T_lmj] + 1 · [Δ ∂_h∂_i Δ ∂_j T_klm]  <sub>fraction dev 7e-15, residual 3e-15</sub>
- [Δ ∂_h∂_i Δ Λ̃_{k,lmj}] = − 2 · [Δ ∂_h∂_i Δ Ω_kj g_lm] + 1/6 · [Δ ∂_h∂_i Δ ∂_k∂_l Ω_mj] − 1 · [Δ ∂_h∂_i Δ ∂_k T_lmj] − 1 · [Δ ∂_h∂_i Δ ∂_j T_klm]  <sub>fraction dev 5e-15, residual 1e-15</sub>
- [Δ ∂_h∂_k Δ Λ̃_{i,lmj}] = + 4 · [Δ ∂_h∂_k Δ Ω_li g_mj] − 1/3 · [Δ ∂_h∂_k Δ ∂_l∂_i Ω_mj] − 2 · [Δ ∂_h∂_k Δ ∂_l T_mij]  <sub>fraction dev 4e-15, residual 9e-15</sub>
- [Δ ∂_h∂_k Δ Λ̃_{l,mij}] = − 4 · [Δ ∂_h∂_k Δ Ω_li g_mj] + 1/3 · [Δ ∂_h∂_k Δ ∂_l∂_i Ω_mj] − 2 · [Δ ∂_h∂_k Δ ∂_i T_lmj]  <sub>fraction dev 3e-14, residual 3e-15</sub>
- [Δ ∂_i Δ ∂_j Λ̃_{h,klm}] = − 2 · [Δ ∂_i Δ ∂_h∂_j T_klm]  <sub>fraction dev 2e-15, residual 5e-15</sub>
- [Δ ∂_i Δ ∂_h Λ̃_{j,klm}] = + 6 · [Δ ∂_i Δ Ω_hj ∂_k g_lm] + 6 · [Δ ∂_i Δ ∂_h Ω_kj g_lm] − 1/2 · [Δ ∂_i Δ ∂_h∂_k∂_l Ω_mj] − 3 · [Δ ∂_i Δ ∂_h∂_k T_lmj] + 1 · [Δ ∂_i Δ ∂_h∂_j T_klm]  <sub>fraction dev 1e-13, residual 4e-15</sub>
- [Δ ∂_i Δ ∂_h Λ̃_{k,lmj}] = − 2 · [Δ ∂_i Δ Ω_hj ∂_k g_lm] − 2 · [Δ ∂_i Δ ∂_h Ω_kj g_lm] + 1/6 · [Δ ∂_i Δ ∂_h∂_k∂_l Ω_mj] − 1 · [Δ ∂_i Δ ∂_h∂_k T_lmj] − 1 · [Δ ∂_i Δ ∂_h∂_j T_klm]  <sub>fraction dev 9e-15, residual 3e-15</sub>
- [Δ ∂_h Δ ∂_i Λ̃_{j,klm}] = + 6 · [Δ ∂_h Δ Ω_ki ∂_j g_lm] + 6 · [Δ ∂_h Δ ∂_i Ω_kj g_lm] − 1/2 · [Δ ∂_h Δ ∂_k∂_l∂_i Ω_mj] − 3 · [Δ ∂_h Δ ∂_k∂_i T_lmj] + 1 · [Δ ∂_h Δ ∂_i∂_j T_klm]  <sub>fraction dev 6e-14, residual 5e-15</sub>
- [Δ ∂_h Δ ∂_i Λ̃_{k,lmj}] = − 2 · [Δ ∂_h Δ Ω_ki ∂_j g_lm] − 2 · [Δ ∂_h Δ ∂_i Ω_kj g_lm] + 1/6 · [Δ ∂_h Δ ∂_k∂_l∂_i Ω_mj] − 1 · [Δ ∂_h Δ ∂_k∂_i T_lmj] − 1 · [Δ ∂_h Δ ∂_i∂_j T_klm]  <sub>fraction dev 5e-14, residual 3e-15</sub>
- [Δ ∂_h Δ ∂_k Λ̃_{i,lmj}] = + 4 · [Δ ∂_h Δ Ω_ki ∂_l g_mj] + 4 · [Δ ∂_h Δ ∂_k Ω_li g_mj] − 1/3 · [Δ ∂_h Δ ∂_k∂_l∂_i Ω_mj] − 2 · [Δ ∂_h Δ ∂_k∂_l T_mij]  <sub>fraction dev 5e-14, residual 2e-15</sub>
- [Δ ∂_h Δ ∂_k Λ̃_{l,mij}] = − 4 · [Δ ∂_h Δ Ω_ki ∂_l g_mj] − 4 · [Δ ∂_h Δ ∂_k Ω_li g_mj] + 1/3 · [Δ ∂_h Δ ∂_k∂_l∂_i Ω_mj] − 2 · [Δ ∂_h Δ ∂_k∂_i T_lmj]  <sub>fraction dev 1e-13, residual 5e-15</sub>
- [Δ Δ ∂_i∂_j Λ̃_{h,klm}] = − 2 · [Δ Δ ∂_h∂_i∂_j T_klm]  <sub>fraction dev 2e-14, residual 1e-14</sub>
- [Δ Δ ∂_h∂_i Λ̃_{j,klm}] = + 6 · [Δ Δ Ω_hi ∂_k∂_j g_lm] + 6 · [Δ Δ ∂_h Ω_ki ∂_j g_lm] + 6 · [Δ Δ ∂_i Ω_hj ∂_k g_lm] + 6 · [Δ Δ ∂_h∂_i Ω_kj g_lm] − 1/2 · [Δ Δ ∂_h∂_k∂_l∂_i Ω_mj] − 3 · [Δ Δ ∂_h∂_k∂_i T_lmj] + 1 · [Δ Δ ∂_h∂_i∂_j T_klm]  <sub>fraction dev 3e-12, residual 7e-14</sub>
- [Δ Δ ∂_h∂_i Λ̃_{k,lmj}] = − 2 · [Δ Δ Ω_hi ∂_k∂_j g_lm] − 2 · [Δ Δ ∂_h Ω_ki ∂_j g_lm] − 2 · [Δ Δ ∂_i Ω_hj ∂_k g_lm] − 2 · [Δ Δ ∂_h∂_i Ω_kj g_lm] + 1/6 · [Δ Δ ∂_h∂_k∂_l∂_i Ω_mj] − 1 · [Δ Δ ∂_h∂_k∂_i T_lmj] − 1 · [Δ Δ ∂_h∂_i∂_j T_klm]  <sub>fraction dev 7e-13, residual 3e-14</sub>
- [Δ Δ ∂_h∂_k Λ̃_{i,lmj}] = + 4 · [Δ Δ Ω_hi ∂_k∂_l g_mj] + 8 · [Δ Δ ∂_h Ω_ki ∂_l g_mj] + 4 · [Δ Δ ∂_h∂_k Ω_li g_mj] − 1/3 · [Δ Δ ∂_h∂_k∂_l∂_i Ω_mj] − 2 · [Δ Δ ∂_h∂_k∂_l T_mij]  <sub>fraction dev 2e-12, residual 3e-14</sub>
- [Δ Δ ∂_h∂_k Λ̃_{l,mij}] = − 4 · [Δ Δ Ω_hi ∂_k∂_l g_mj] − 8 · [Δ Δ ∂_h Ω_ki ∂_l g_mj] − 4 · [Δ Δ ∂_h∂_k Ω_li g_mj] + 1/3 · [Δ Δ ∂_h∂_k∂_l∂_i Ω_mj] − 2 · [Δ Δ ∂_h∂_k∂_i T_lmj]  <sub>fraction dev 3e-12, residual 4e-14</sub>
- [Δ Δ Λ̃_{i,hkj} g_lm] = + 4 · [Δ Δ Ω_hi g_kl g_mj] − 1/3 · [Δ Δ ∂_h∂_i Ω_kj g_lm] − 2 · [Δ Δ ∂_h T_kij g_lm]  <sub>fraction dev 5e-13, residual 9e-14</sub>
- [Δ Δ Λ̃_{i,hkl} g_mj] = + 6 · [Δ Δ Ω_hi g_kl g_mj] − 1/2 · [Δ Δ ∂_h∂_k Ω_li g_mj] − 3 · [Δ Δ ∂_h T_kli g_mj] + 1 · [Δ Δ ∂_i T_hkl g_mj]  <sub>fraction dev 3e-13, residual 5e-14</sub>
- [Δ Δ Λ̃_{i,hkl} Ω_mj] = + 6 · [Δ Δ Ω_hi Ω_kj g_lm] − 1/2 · [Δ Δ Ω_hi ∂_k∂_l Ω_mj] − 3 · [Δ Δ Ω_hi ∂_k T_lmj] + 1 · [Δ Δ Ω_hi ∂_j T_klm]  <sub>fraction dev 2e-13, residual 2e-14</sub>
- [Δ Δ Λ̃_{h,kij} g_lm] = − 4 · [Δ Δ Ω_hi g_kl g_mj] + 1/3 · [Δ Δ ∂_h∂_i Ω_kj g_lm] − 2 · [Δ Δ ∂_i T_hkj g_lm]  <sub>fraction dev 3e-13, residual 4e-14</sub>
- [Δ Δ Λ̃_{h,kli} g_mj] = − 2 · [Δ Δ Ω_hi g_kl g_mj] + 1/6 · [Δ Δ ∂_h∂_k Ω_li g_mj] − 1 · [Δ Δ ∂_h T_kli g_mj] − 1 · [Δ Δ ∂_i T_hkl g_mj]  <sub>fraction dev 1e-13, residual 3e-14</sub>
- [Δ Δ Λ̃_{h,kli} Ω_mj] = − 2 · [Δ Δ Ω_hi Ω_kj g_lm] + 1/6 · [Δ Δ Ω_hi ∂_k∂_l Ω_mj] − 1 · [Δ Δ Ω_hi ∂_k T_lmj] − 1 · [Δ Δ Ω_hi ∂_j T_klm]  <sub>fraction dev 4e-14, residual 2e-14</sub>
- [Δ Δ Λ̃_{h,klm} g_ij] = − 2 · [Δ Δ ∂_h T_klm g_ij]  <sub>fraction dev 5e-15, residual 3e-15</sub>

**Λ antisym** (22)

- [v^V_h v^V_i Λ_{j,klm}] = + 1 · [v^V_h v^V_i Λ_{k,lmj}] + 1 · [v^V_h v^V_i ∂_k∂_l g_mj] − 1 · [v^V_h v^V_i ∂_k∂_j g_lm]  <sub>fraction dev 1e-14, residual 8e-15</sub>
- [v^V_h v^V_k Λ_{i,lmj}] = + 1 · [v^V_h v^V_k Λ_{l,mij}] + 1/2 · [v^V_h v^V_k ∂_l∂_m g_ij] − 1/2 · [v^V_h v^V_k ∂_i∂_j g_lm]  <sub>fraction dev 4e-15, residual 5e-15</sub>
- [∂_i Δ v^V_h Λ_{j,klm}] = + 1 · [∂_i Δ v^V_h Λ_{k,lmj}] + 1 · [∂_i Δ v^V_h ∂_k∂_l g_mj] − 1 · [∂_i Δ v^V_h ∂_k∂_j g_lm]  <sub>fraction dev 5e-15, residual 7e-15</sub>
- [∂_h Δ v^V_i Λ_{j,klm}] = + 1 · [∂_h Δ v^V_i Λ_{k,lmj}] + 1 · [∂_h Δ v^V_i ∂_k∂_l g_mj] − 1 · [∂_h Δ v^V_i ∂_k∂_j g_lm]  <sub>fraction dev 1e-14, residual 1e-14</sub>
- [∂_h Δ v^V_k Λ_{i,lmj}] = + 1 · [∂_h Δ v^V_k Λ_{l,mij}] + 1/2 · [∂_h Δ v^V_k ∂_l∂_m g_ij] − 1/2 · [∂_h Δ v^V_k ∂_i∂_j g_lm]  <sub>fraction dev 6e-15, residual 4e-15</sub>
- [∂_h Δ ∂_i Δ Λ_{j,klm}] = + 1 · [∂_h Δ ∂_i Δ Λ_{k,lmj}] + 1 · [∂_h Δ ∂_i Δ ∂_k∂_l g_mj] − 1 · [∂_h Δ ∂_i Δ ∂_k∂_j g_lm]  <sub>fraction dev 4e-15, residual 2e-15</sub>
- [∂_h Δ ∂_k Δ Λ_{i,lmj}] = + 1 · [∂_h Δ ∂_k Δ Λ_{l,mij}] + 1/2 · [∂_h Δ ∂_k Δ ∂_l∂_m g_ij] − 1/2 · [∂_h Δ ∂_k Δ ∂_i∂_j g_lm]  <sub>fraction dev 3e-15, residual 2e-15</sub>
- [Δ ∂_h v^V_i Λ_{j,klm}] = + 1 · [Δ ∂_h v^V_i Λ_{k,lmj}] + 1 · [Δ ∂_h v^V_i ∂_k∂_l g_mj] − 1 · [Δ ∂_h v^V_i ∂_k∂_j g_lm]  <sub>fraction dev 1e-14, residual 8e-15</sub>
- [Δ ∂_h v^V_k Λ_{i,lmj}] = + 1 · [Δ ∂_h v^V_k Λ_{l,mij}] + 1/2 · [Δ ∂_h v^V_k ∂_l∂_m g_ij] − 1/2 · [Δ ∂_h v^V_k ∂_i∂_j g_lm]  <sub>fraction dev 3e-15, residual 3e-15</sub>
- [Δ v^V_i ∂_h Λ_{j,klm}] = + 1 · [Δ v^V_i ∂_h Λ_{k,lmj}] + 1 · [Δ v^V_i ∂_h∂_k∂_l g_mj] − 1 · [Δ v^V_i ∂_h∂_k∂_j g_lm]  <sub>fraction dev 3e-14, residual 2e-14</sub>
- [Δ v^V_h ∂_i Λ_{j,klm}] = + 1 · [Δ v^V_h ∂_i Λ_{k,lmj}] + 1 · [Δ v^V_h ∂_k∂_l∂_i g_mj] − 1 · [Δ v^V_h ∂_k∂_i∂_j g_lm]  <sub>fraction dev 1e-14, residual 2e-14</sub>
- [Δ v^V_h ∂_k Λ_{i,lmj}] = + 1 · [Δ v^V_h ∂_k Λ_{l,mij}] + 1/2 · [Δ v^V_h ∂_k∂_l∂_m g_ij] − 1/2 · [Δ v^V_h ∂_k∂_i∂_j g_lm]  <sub>fraction dev 2e-14, residual 7e-15</sub>
- [Δ ∂_h∂_i Δ Λ_{j,klm}] = + 1 · [Δ ∂_h∂_i Δ Λ_{k,lmj}] + 1 · [Δ ∂_h∂_i Δ ∂_k∂_l g_mj] − 1 · [Δ ∂_h∂_i Δ ∂_k∂_j g_lm]  <sub>fraction dev 6e-15, residual 6e-15</sub>
- [Δ ∂_h∂_k Δ Λ_{i,lmj}] = + 1 · [Δ ∂_h∂_k Δ Λ_{l,mij}] + 1/2 · [Δ ∂_h∂_k Δ ∂_l∂_m g_ij] − 1/2 · [Δ ∂_h∂_k Δ ∂_i∂_j g_lm]  <sub>fraction dev 6e-15, residual 7e-15</sub>
- [Δ ∂_i Δ ∂_h Λ_{j,klm}] = + 1 · [Δ ∂_i Δ ∂_h Λ_{k,lmj}] + 1 · [Δ ∂_i Δ ∂_h∂_k∂_l g_mj] − 1 · [Δ ∂_i Δ ∂_h∂_k∂_j g_lm]  <sub>fraction dev 2e-14, residual 2e-14</sub>
- [Δ ∂_h Δ ∂_i Λ_{j,klm}] = + 1 · [Δ ∂_h Δ ∂_i Λ_{k,lmj}] + 1 · [Δ ∂_h Δ ∂_k∂_l∂_i g_mj] − 1 · [Δ ∂_h Δ ∂_k∂_i∂_j g_lm]  <sub>fraction dev 2e-14, residual 1e-14</sub>
- [Δ ∂_h Δ ∂_k Λ_{i,lmj}] = + 1 · [Δ ∂_h Δ ∂_k Λ_{l,mij}] + 1/2 · [Δ ∂_h Δ ∂_k∂_l∂_m g_ij] − 1/2 · [Δ ∂_h Δ ∂_k∂_i∂_j g_lm]  <sub>fraction dev 7e-15, residual 8e-15</sub>
- [Δ Δ ∂_h∂_i Λ_{j,klm}] = + 1 · [Δ Δ ∂_h∂_i Λ_{k,lmj}] + 1 · [Δ Δ ∂_h∂_k∂_l∂_i g_mj] − 1 · [Δ Δ ∂_h∂_k∂_i∂_j g_lm]  <sub>fraction dev 1e-13, residual 1e-13</sub>
- [Δ Δ ∂_h∂_k Λ_{i,lmj}] = + 1 · [Δ Δ ∂_h∂_k Λ_{l,mij}] + 1/2 · [Δ Δ ∂_h∂_k∂_l∂_m g_ij] − 1/2 · [Δ Δ ∂_h∂_k∂_i∂_j g_lm]  <sub>fraction dev 4e-15, residual 7e-15</sub>
- [Δ Δ Λ_{i,hkj} g_lm] = + 1 · [Δ Δ Λ_{h,kij} g_lm] + 1/2 · [Δ Δ g_hk ∂_l∂_m g_ij] − 1/2 · [Δ Δ g_hk ∂_i∂_j g_lm]  <sub>fraction dev 3e-13, residual 3e-13</sub>
- [Δ Δ Λ_{i,hkl} g_mj] = + 1 · [Δ Δ Λ_{h,kli} g_mj] + 1 · [Δ Δ g_hi ∂_k∂_l g_mj] − 1 · [Δ Δ g_hi ∂_k∂_j g_lm]  <sub>fraction dev 4e-13, residual 3e-13</sub>
- [Δ Δ Λ_{i,hkl} Ω_mj] = + 1 · [Δ Δ Λ_{h,kli} Ω_mj] + 1 · [Δ Δ Ω_hi ∂_k∂_l g_mj] − 1 · [Δ Δ Ω_hi ∂_k∂_j g_lm]  <sub>fraction dev 5e-14, residual 6e-14</sub>
