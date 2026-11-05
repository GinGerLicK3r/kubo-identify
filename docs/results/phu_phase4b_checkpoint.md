# Phase 4b checkpoint: setup (Task A) and the n = 6 label census (Task B)

*Branch `feature/phu-phase4`, 2026-11-04. Exploratory work in the user's lane, not a ticket. macOS 15.2 (arm64), Python
3.12.7, NumPy 2.5.4. Code written with Claude Code (Opus 5.5) under the user's direction; disclose as AI-tool use per the
course rules. Notation: `docs/notes/CONVENTIONS.md` v13 (commit d47a5fa) and Appendix N of the Phase 4b specification.*

**Blind rule.** Manuscript Eq. (24) (every part of it) and the equation following (23), the user's multiband hand
expansions, Kozii et al., PRL 126, 156602 (2021), Supplemental Material Section I.C, and manuscript Eqs. (13), (15), (18)
were not looked at, reconstructed or used.

**Sources.** Scripts are in `studies/phu/q2_named/` (new; it imports the Phase 4a study code in
`studies/phu/fourth_order/` unchanged) and write to `results/` there.

**Decisions taken at the plan stage (the user's OK, 2026-11-04).**
1. The fresh held-out set is named PHU_U1–U9 (PHU_W1–W6 already exist: the exposed Phase 2b held-out set).
2. Energy blocks (Task C1) use energies as differences from ε^ν: ε^γ − ε^ν, ε^μ − ε^ν, ε^λ − ε^ν, plus all velocities
   and accelerations.
3. Runs were launched with the old swap (7.7 GB, not growing; it belongs to other applications). Swap was checked before and
   watched during every run; it did not grow (7,731 MB → 7,723 MB).
4. Relations valid only for d ≤ 3 cannot be detected without 4D models; 3D-valid relations are accepted and the 2D-only ones
   reported.

## 1. Task A

| Item | Result | Source |
|---|---|---|
| Conventions v13 copied over `docs/notes/CONVENTIONS.md` | commit d47a5fa | — |
| Held-out PHU_U1–U9 | committed before any use (commit 58fa3e3); `heldout_4b.json`, SHA-256 `e2cb1483…f4181d215`. Only spectra and 2D lattice Chern numbers were computed. 5 min, 0.3 GB | `make_heldout.py` |
| Frozen formula (`fourth_order/g_formula_frozen.json`, commit a1217b6) against the stored labels | PHU_F3 (3D n = 5): 2.9e−15; PHU_S1 (2D n = 6): 5.3e−15 (worst pointwise error / largest label; 64 points, every ordered pair, every letter assignment). Cache files match their manifests. The formula was not changed | `a_check.py` → `results/a_check.json` |

**Held-out models** (adjacent gaps, minimum over the gap grid; 2D lattice Chern numbers):

| Model | d | n | Category | Adjacent gaps | Chern numbers |
|---|---|---|---|---|---|
| PHU_U1 | 2 | 4 | normal | 0.643, 0.684, 0.399 | (0, 0, 0, 0) |
| PHU_U2 | 2 | 5 | Chern | 0.389, 0.420, 0.407, 0.393 | (−1, 1, 0, 0, 0) |
| PHU_U3 | 2 | 6 | small gap | 0.065, 0.521, 0.658, 0.372, 0.849 | (0, 0, 0, 0, 0, 0) |
| PHU_U4 | 2 | 6 | Chern | 0.355, 0.350, 0.352, 0.571, 0.357 | (0, −1, 2, −1, 0, 0) |
| PHU_U5 | 3 | 4 | small gap | 0.344, 0.485, 0.095 | — |
| PHU_U6 | 3 | 5 | normal | 1.239, 1.452, 0.942, 0.733 | — |
| PHU_U7 | 3 | 5 | small gap | 0.203, 0.190, 0.051, 0.251 | — |
| PHU_U8 | 3 | 6 | normal | 1.187, 0.634, 0.827, 0.331, 1.059 | — |
| PHU_U9 | 3 | 6 | normal | 0.737, 0.487, 1.005, 0.913, 0.881 | — |

## 2. Task B: the n = 6 label census

**What is counted** (as in Phase 4a, Task G census). For each group, labeled by its fixed bands: the count-4 traces of the
frozen formula's terms, each summand taken before its band sums, with the summed bands as fixed group labels and every
placement of the letters. A group labeled by its fixed bands also contains traces with internal sums over the other bands.
Such sums depend on how the other bands split, so they are not two-state (or three-state) content of the fixed bands
(conventions v13 wording). These are compared with the census spaces of the same data set (`census.run_dataset`, unchanged):
B = the lower groups plus products of second-order invariants; layers L0 (derivatives and products of the named invariants
through third order), L1 (+ the loop traces J3, J4, J6, J7), L2 (+ unit-weight internal band sums). The numbers are
**independent real functions, counted as index templates** (tensor identities over every letter and band assignment).

Data: development models with normal or Chern gaps, 2D n = 6 PHU_S1–S3 (grid N = 8), 3D n = 6 PHU_S6 (the only 3D n = 6
development model without a small gap; grid N = 4). Rows: 12,000 to 40,000 per group.

Each entry: label trace columns / new independent real functions beyond B / remaining after L0, L1, L2. 3D n = 5 is the
Phase 4a result (`fourth_order/results/g_census.json`), for comparison.

| Group | 3D n = 5 (Phase 4a) | 2D n = 6 | 3D n = 6 |
|---|---|---|---|
| two-state | 236 / 109 / 74, 62, **0** | 236 / 82 / 59, 50, **0** | 236 / 109 / 74, 62, **0** |
| three-state | 244 / 113 / 96, 26, **0** | 244 / 82 / 82, 54, **0** | 244 / 118 / 118, 72, **0** |
| four-state | 60 / 5 / 5, **0**, 0 | 60 / 23 / 23, **0**, 0 | 60 / 35 / 35, **0**, 0 |

**Verdict: L2 suffices for the label on n = 6, in 2D and in 3D.** Nothing remains after L2 in any group, so Task C goes
ahead. Inverse-metric and normal-frame columns are not needed.

Reading:
- **Two-state:** the same counts for n = 5 and n = 6 (3D).
- **Three-state:** the label carries 118 functions beyond B for n = 6 against 113 for n = 5. After L1, 72 remain against 26:
  the label needs more of the fourth-band sums of J7 when there are more bands outside the triple. L2 still closes it.
- **Four-state:** 35 functions beyond B for n = 6 against 5 for n = 5, all spanned by the J7 traces (L1). The growth is the
  n-dependence seen in the 4a census: with only one band outside the quadruple (n = 5), most of J7's content is already in
  the lower groups' band sums.
- **The 2D counts are lower** in the two- and three-state groups (antisymmetrization over three indices vanishes in 2D).
- **One numerical artifact (2D four-state).** The label's four-state traces have one direction "outside the census trace
  span". That is impossible, because these traces are themselves census traces. It is the same borderline direction as in the
  4a 2D four-state census (kept and dropped singular values about 1e−9 and 6e−10; census remaining after L1 = 1). The label's
  own count after L1 is 0. In 3D every gap is clean.
- The census spaces reproduce Phase 4a exactly (3D n = 6: per-group ranks +11/+102, +75/+178, +138/+210, +69/+81).

**Runs** (measured with `/usr/bin/time -l`; one job at a time):

| Run | predicted (plan) | corrected before launch | measured time | peak memory (max resident) |
|---|---|---|---|---|
| `b_census.py 2 6` (pilot) | 8–10 min, 12–14 GB | 20–25 min | 28.8 min | 5.1 GB |
| `b_census.py 3 6` | 8–10 min, 12–14 GB | 30–35 min | 30.2 min | 6.3 GB |

The plan's time estimate was wrong: I read the 4a log times as running totals, but they are times per group. I corrected it
during the pilot. The memory estimate was too high (the 4a 12.3 GB figure was for a larger run). Task B took 59 min against its
1-hour budget. Outputs: `results/b_census_2D_n6.json`, `results/b_census_3D_n6.json`, logs `results/log_b_census_*.txt`, timing
`results/time_b_census_*.txt`.

## 3. Task C1, first check (already done)

The frozen formula splits exactly into energy blocks, one per monomial of the energy variables (ε^γ − ε^ν, ε^μ − ε^ν,
ε^λ − ε^ν, velocities, accelerations), over (ε^γ − ε^ν)²: 25 blocks (one representative per set of monomials related by
ij-antisymmetry and hk-symmetry). The 13 monomials that contain ε^ν drop out: the label does not change when every energy is
shifted by the same constant. Reassembled from the blocks, without ε^ν, the formula is reproduced to ≤ 5.8e−15 on one model
each of 2D and 3D, n = 4, 5, 6 (`c1_check.py` → `results/c1_check.json`).
