# Matched-spectrum coefficient identification — Q1_2B_ID001

The user authorized the proposed identifiability pilot on 2026-10-17. It is
complete and READY_FOR_REVIEW; local success is not scientific acceptance.
The earlier sparse, NN001, and NN002 experiments remain unchanged.

## What was tested

Write `H(k)=d0(k) I+r(k) n(k).sigma`, with positive r and a periodic unit vector n.
The energies are `d0 +/- r`, while the projectors depend only on n. Eight
identification textures share six fixed spectral profiles. At each k, stack
the eight independent Kubo responses and four numerical geometric features:

`Y_h(k) = sum_a G_ha(k) C_a(Delta(k), Sx(k), Sy(k))`.

A column-scaled SVD least-squares solve recovers the four coefficient values
at each spectral point. Neither the known coefficient formula nor analytical
geometry enters this solve. All 65,536 N256 points are retained. All coefficient
tables are frozen before four new geometry families are evaluated. These are
geometry-transfer tests at matched spectral inputs, not unseen-spectrum tests.

Eight narrow perturbations of one texture provide a conditioning-only control;
their Kubo labels are not calculated. The diverse and narrow designs were
fixed before computation, with the same column scaling. This measures a
conditioning improvement, not a direct neural-accuracy improvement.

## Findings

Both designs have rank four at every sampled point, but their stability differs:

| Column-scaled condition number | Narrow variations | Diverse geometries |
|---|---:|---:|
| Median | 772.806 | 4.66065 |
| Maximum | 11,942.0 | 91.9644 |

The ratio of medians is 165.815. The diverse design passes the fixed maximum
condition limit of 1000 everywhere, including the N128 refinement grid.

| Coefficient | N256 error against source after freeze |
|---|---:|
| C1, source Sx/Delta | 0.23151% relative L2 |
| C2, source -Sy/Delta | 0.12363% relative L2 |
| C3, source -1 | 0.06247% relative L2 |
| C4, source 0 | 0.000207478 absolute RMS |

Errors aggregate all six spectra and all momentum points; zero-reference
spectral profiles remain in the absolute error numerator. Refinement errors
at matched points have N256/N128 ratios 0.24999, 0.24989, 0.24990, and 0.24954.
This supports second-order finite-difference error as the dominant error in
this pilot. It does not establish an exact continuum identity by learning.

Combining the four held-out geometries with six spectral profiles gives 24 full-grid
tests: RMS of per-case relative response errors **0.0652711%**, worst case
**0.104097%**. Every case meets the 1% goal. All coefficient goals pass.
The analytical identity, used only after freezing for diagnosis, agrees with
independent Kubo responses to a maximum relative error of 7.78e-16. Using the
exact coefficients with finite-difference geometry instead gives 0.07747%
aggregate response error; recovered coefficients can partly absorb FD bias.

## Evidence and limitations

Eight tests pass. The checks include exact isospectrality, Hamiltonian matrix
derivatives, an independent finite-q Kubo comparison, occupations and gaps,
phase invariance, numerical/analytical geometry comparison, grid refinement,
full-grid rank, saved prediction reconstruction, freeze/exposure chronology,
and preservation of earlier evidence and the append-only ledger.

The output is a table of recovered coefficient values at sampled spectral
inputs. No global coefficient spline, neural network, or symbolic equation
was trained in this task. The angular textures are topologically trivial.
Full rank is established on the finite grids and this fixed geometric basis;
it is not a uniqueness theorem for every two-band Hamiltonian. The current
target remains the reduced static interband q1 kernel with the established
momentum convention and band occupations, not the complete conductivity.

This pilot spent 33.587276 accounted numerical subprocess seconds. Project
consumption is now 339.612413/600 seconds; 260.387587 remain. Unused allowance
is not authorization for another experiment. I09-I12 are now exposed tests.

- [Return report](../workflow/outbox/Q1_2B_ID001/report.md)
- [Metrics](../workflow/outbox/Q1_2B_ID001/metrics.json)
- [Return ZIP](../workflow/outbox/Q1_2B_ID001_return.zip)
- [Frozen design](../configs/Q1_2B_ID001.json)
- [Hamiltonian implementation](../src/qgeom/q1_isospectral_model.py)
- [Identification implementation](../src/qgeom/q1_identifiability.py)

![Conditioning](../workflow/outbox/Q1_2B_ID001/conditioning.png)
![Recovery and transfer](../workflow/outbox/Q1_2B_ID001/recovery_transfer.png)
