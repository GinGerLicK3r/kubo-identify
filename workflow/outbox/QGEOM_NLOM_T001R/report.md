# QGEOM_NLOM_T001R return

Version 1.0. **NONZERO_FINITE_SAMPLE_CALIBRATION_PASS**. The fixed signed-scalar
model passes the nonzero gate and all prescribed perturbative/Floquet checks.
This calibrates a finite open-sample raw quantum orbital response. It is not a
bulk geometric formula, coefficient discovery, or a new physical law.

## Inputs, symmetry and preserved history

Entry branch research/nonlinear-orbital-magnetization; entry HEAD
69bb59eead8e260ddec044587c91ca27029862be. The immutable baseline commit remains
50b73ee6bb3c9f664af9e5172c5c0fd0161c2220 and its annotated local tag remains
baseline-ulrich-t009-validated. The prior archive matches
4634925d2d079c35d2a30b107a313ddb98b1996a70b55c0c3134f67e624913d7 exactly.
The prior construction/configuration identities and all five mandated generic
source hashes match the handoff. The prior result/STOP and its false Floquet
authorization remain unchanged. All 898 protected files passed final preservation.

The supplied antiunitary proof was independently re-derived in
SYMMETRY_REVISION_DERIVATION.md and checked using the two saved model arrays and
24 saved densities, without old response solves. All 34 null-symmetry checks
passed. The maximum absolute rho20 oddness residual was
4.5352869545307761e-17; the nonzero density norms range
from 0.0017804616504699907 to 0.0042838608993871511.
This explains the original total-moment null for that source/preparation; it
does not relabel the original nonzero calibration attempt as successful.

## Fixed new calculation

Only Tx -> Tx+s*.22 I/2 and Ty -> Ty-s*.13 I/2 were added, s=+1,-1. Embedding,
onsite/traceless hopping, boundaries, filling, temperature, charge and field
conventions are unchanged. Full magnetic and current operators were recomputed
from each new Hamiltonian, including every scalar bond. Four signed models passed
68 original operator gates and 20 signed-identity/full-moment controls. Their
gaps are 2x2_s+1: 5.44670165845, 2x2_s-1: 5.44670165845, 3x2_s+1: 5.29394590503, 3x2_s-1: 5.29394590503. Paired gaps agree within the frozen threshold; each size
uses its +s gap to define the common paired frequencies before response access.

All 48 prescribed primary cases ran once with the unchanged operator and
entrywise density routines. The 480 response/reality checks, 324 origin/current/
basis/helicity/linear checks and 24 signed-response checks passed. All attempted
arrays and scalar predictions were saved before testing. Both required circular
reference cases (+s, 2x2, omega/g=.27) have |Re kappa| =
9.648356747714345e-07, exceeding the 1e-8 floor; their route
disagreement is 1.1175138439439026e-19. The plus helicity has
negative kappa and the minus helicity positive kappa. No magnitude or sign was
fed to the independent finite-field solver.

The new task-specific prediction freeze binds all 48 predictions, source,
repair, configuration and model identities, with nonvacuity_passed=true and
authorizes_floquet=true. Mocked tests reject the old copied freeze, missing/false
flags, wrong task/case count, missing records, and mismatched source/model hashes.

## Independent finite-field validation

Exactly 36 finite-field Sambe eigensolves ran at the prescribed model, frequency,
polarizations, M=1,2, all three amplitudes and both signs. All raw field moments,
occupied vectors, assignments, subspace overlaps, finite differences and both
Richardson estimates are saved. The minimum central occupied overlap was
0.99997226613427326; no duplicate replicas or
tracking failures occurred. All 120 Floquet checks passed, including amplitude
and cutoff comparisons and the linear null. The generic Floquet implementation
is byte-identical to T001; its finite-field behavior was first tested here.

| Final M=2 comparison | Absolute error | Actual relative error | Gate branch |
|---|---:|---:|---|
| x_linear | 0 | not applicable | absolute_floor |
| circular_plus | 1.03976697527e-11 | 1.0776622407895949e-05 | absolute_floor |
| circular_minus | 1.03976697527e-11 | 1.0776622407895949e-05 | absolute_floor |

The circular gate was max(5e-5*|kappa|,1e-9*max(||m||,1))=1e-9, so the
absolute floor determined acceptance. The measured circular relative error
1.07766224079e-05 is reported as an observation,
not as a relative-accuracy guarantee supplied by an absolute-floor gate.
Roundoff-amplification indicators and all amplitude/cutoff errors are retained.

## Tests, repair and accounting

Five focused tests passed after one diagnosed implementation repair. In the
first attempt, two mock guard tests encountered Windows temporary-folder write
and cleanup permissions before their assertions; three other tests passed.
The failed traceback, source and 0.663838999986 seconds remain recorded.
The repair retained mock fixtures in the task output, closed file handles and
bound the successful retry to an immutable repair record. No density, magnetic,
Liouvillian, embedding or Floquet solver was changed; no scientific settings,
thresholds or response-exposed inputs were changed. No solved stage was repeated.

There are 1070 passing scientific table rows. Task use:
19.218149399967 /150 seconds, including failure and retry.
Cumulative use: 969.209917700135 /1200 seconds;
remaining: 230.790082299865 seconds. CPU, two numerical
threads, one worker. Peak measured subprocess memory:
74219520 bytes, below the advisory 2 GiB.
The historical ledger is an unchanged byte prefix; no reset or ceiling increase.

The return includes exact wrapper/child argv, stdout, versions/BLAS environment,
source/configuration/data hashes, original and repaired source snapshots,
exposure chronology, reviewed staged/committed diffs, Git map and updated state.
Return assembly only reads/copies/hashes files and summarizes saved scalars.
Local scoped commits were made on the existing research branch; no push, merge,
history rewrite, destructive cleanup, installation, cloud service or subagent.

## Stop and limitations

The finite_sample_total representation uses a spinless q=-1, hbar=1, T=0,
mu=0 adiabatically continued occupied projector, clean and off resonance.
No spin or intra-orbital atomic moment is included. No ML, geometric channel,
tomography, regression, symbolic search, q expansion, bulk limit or literature
final answer entered this task. The semiclassical QCNM branch remains blocked.

This checkpoint is closed for review. A proposed future step is a separately
reviewed bulk electromagnetic source and multipole/contact-term construction,
not an automatic calculation or geometry-discovery task.
