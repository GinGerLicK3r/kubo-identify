# Ulrich nonlinear DC Hall projection — ULRICH_NLHE_T002

Status: **READY_FOR_REVIEW**, T=0 only, under the provisional S8 unit-integral
spectral normalization. The complete microscopic tensor now has a separate,
generic Ohmic/Hall projection. This checkpoint establishes numerical consistency
of that operational label on exposed calibration controls. It does not recover
a geometric response formula or establish convergence of the integrated response.

`qgeom.observables.tensor_projection.project_quadratic_tensor` accepts real,
finite arrays with trailing `(a,b,c)` axes of equal dimension. It requires
input-index symmetry and returns `.ohmic` and `.hall`, preserving the shape:

```text
O[a,b,c] = (raw[a,b,c] + raw[b,c,a] + raw[c,a,b]) / 3
H = raw - O
H[y,x,x] = (2/3) * (raw[y,x,x] - raw[x,x,y])
```

The projector imports only NumPy and `dataclasses`. `quadratic_current` and
`cubic_power` supply the field contractions. The Ulrich adapter calls the
unchanged `NonlinearDCGreenFunction` for the six independent tensor components;
direct exchange tests precede filling the mirrored input indices. All eleven
identical T001 `y;xx` grid arrays were reused exactly. No source-answer geometric
expression, tomography, regression or symbolic search was used.

Six focused tests and 765 pipeline checks passed. A subsequent inspection found
that the recovered missing-exchange mutation also halved the contact vertex.
One documented repair changed it to omit only the exchange term while retaining
the full contact. The existing frozen seed-913 test passed again, detecting all
three isolated mutations. Original source, results and freeze remain preserved;
the physical arrays were not recomputed. Seven test executions represent six
unique tests, with one targeted repeat.

| Diagnostic | Largest observed error |
|---|---:|
| Synthetic dimension 2/3/4 algebra, normalized | 5.95718e-16 |
| Physical tensor projection checks, normalized | 9.96014e-16 |
| Hall power contraction, normalized | 3.40780e-16 |
| Independent raw `x;xy` eigenbasis sum, relative | 1.30063e-14 |
| Constant orbital U(2) covariance, relative | 6.78025e-14 |
| Common energy-zero shift, relative | 3.22246e-15 |
| UI integrated inversion null, absolute | 1.74182e-14 |

All sixteen frozen U1/U2 signal samples pass the nonzero-Hall gate; their
`abs(H[y,x,x])/RMS(raw)` ratios range from 0.00553508 to 1.16637 against a 1e-8
threshold. Minimum sampled two-band gap is 2.88, above the prescribed floor 1.

The grid means remain sensitive. At U1, mu=-2.9, Gamma=0.18, Hall `y;xx` changes
from +0.000797256598 at N=12 to -0.025742860275 at N=20. All four active U1/U2
chemical-potential conditions change the sign of this mean between the two
grids. These are sensitivity diagnostics, not converged conductivities. The
single predeclared Gamma=0.28 condition ran only after primary gates passed.

T001's failed finite-temperature quadrature check remains a limitation; its
GL96/GL128 relative error is 0.66206936. The source normalization discrepancy
remains unresolved. Constant orbital covariance does not establish covariance
under a momentum-dependent basis change. Vertex corrections, continuum/clean
limits and final geometric identification are outside this checkpoint.

Work from **Review course schedule and files** was recovered into this canonical
repository. Its QCNM, QCNM revision and Ulrich T001 returns already matched
byte-for-byte; T002 had only preflight files and two unexecuted drafts. QCNM gates
remain closed. All 3,727 prior output files and 168 preexisting qgeom source files
are hash-preserved, as is the old ledger prefix.

Task scientific/test consumption: **4.430609200033359 / 100 seconds**, five
accounted commands, one diagnosed repair. Project cumulative consumption:
**714.8657760002371 / 900 seconds**; remaining **185.13422399976288 seconds**.
No new final holdouts were opened. U1/U2/UI remain exposed calibration controls.
No dependency installation or GitHub push occurred.

The complete report, CSVs, arrays, source snapshots/diff, immutable design and
repair records, commands/logs and updated ledger are in
[`ULRICH_NLHE_T002_return.zip`](../workflow/outbox/ULRICH_NLHE_T002_return.zip).
The next experiment requires separate review and authorization.
