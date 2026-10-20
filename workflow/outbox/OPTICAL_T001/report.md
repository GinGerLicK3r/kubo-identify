# OPTICAL_T001 version 1.0

Status: **READY_FOR_REVIEW**. The fixed calibration passed locally. This does
not grant scientific acceptance or authorize T002, training, or publication.

## SOURCE — supplied scope and information boundary

The only optical label source is the microscopic ordered-pair current formula
in the supplied TASK_OPTICAL_T001_BLIND.md. Both n!=m pairs are retained with
prefactor +i, z=omega+i eta and time convention exp(-i omega t), in e=hbar=a=1
units. H and analytic J=partial H are numerically diagonalized. Sigma_abs is
(sigma+sigma^dagger)/2; the targets are Re(sigma_abs_xx) and Im(sigma_abs_xy).
No intraband/contact/diamagnetic/Drude term is appended to the specified kernel.

No paper or online answer key was searched, read or compared. Related known
identities were already present in earlier chat/project instructions, so this
report discloses that awareness rather than claiming a blank knowledge state.
Those identities and previous learned coefficients were not used to construct
labels, features, scales, thresholds or recovered coefficient targets.
SOURCE_MAPPING.md records conventions and the scope of independent checks.

The ticket fixes four spectra, sixteen jets, all six channels for both targets,
and two N=12 periodic orientation controls. This implementation chooses one
already exposed frequency omega=0.8, eta=0.12 for the periodic diagnostic and
predeclares disjoint eight-jet halves for repeatability. No additional bank,
frequency sweep, final Hamiltonian, smooth coefficient fit or symbol search ran.

## DERIVED — implementation and independent checks

The generic raw optical backend uses only bare matrices, eigenvectors,
occupations and the supplied current formula. The Hermitian projection is a
separate measurement helper. It imports neither geometry nor learning code.
The benchmark uses the existing RawObservable contract, PointState,
MatrixJetModel, StructureGrammar, build_discovery_dataset and unchanged
tomograph_coefficients. No second coefficient solver or result object was added.

The structure path separately evaluates spectral projector derivatives. Its
curvature convention is A=i<u|du>, Omega_xy=i Tr(P[dPx,dPy]); metric and velocity
columns are independently evaluated. All g_xx, g_yy, g_xy, Omega_xy,
v_lower_x_sq and v_upper_x_sq columns enter both targets without energy factors
or pruning. Channel tensor and conjugation-parity metadata are frozen.

The nongeometric control contracts Tr(P_n J_a P_m J_b) directly in the orbital
basis on fixed jet 0, with separate code for both ordered terms. It shares the
given microscopic expression and numerical eigensystem, not a geometric
answer. It is an independent contraction check, not an independent coupling
derivation. No Liouvillian equivalence to the new optical tensor is claimed.

The generic additions are documented in GENERIC_API_CHANGE_JUSTIFICATION.md:
optical evaluator/projections, one curvature primitive, an immutable design
record helper in the existing freeze module, import audit roots and task limits
in the existing numerical runner. Existing Q1/DC/Xiang raw kernels and the
common tomography/dataset code remain unchanged. No train/final split was
invented for exposed calibration probes; existing tomography validates the
disjoint subset memberships. The common freeze helper protects the design.

## MEASURED — fixed numerical results

One targeted process passed **12 unittest methods** and **336
numerical/provenance checks**. There were zero failed checks, repairs or bank
reselections. The full 16-jet bank generated with seed 20261018 was used as
drawn; no candidate screening occurred. All four full and eight half designs
had rank six. The maximum scaled full/half condition was
11.4902690553, below 100. Scales are RMS sizes
of all sixteen structural rows per spectrum and column, with no centering.

All eight target/spectrum tomography cases passed. Maximum physical-coordinate
label reconstruction relative L2 was
1.18287815243e-15 (limit 1e-10); maximum
half-bank coefficient relative disagreement was
6.25092319217e-15 (limit 1e-8).
Near-zero diagnostics use the frozen 1e-12 norm scale and report absolute errors;
the common solver's absolute RMS/residual and coefficient-norm fallbacks remain
unchanged. Every coefficient, scale, rank, singular value and subset solution
is saved, including numerical nonzeros on the decoy channels.

The largest tested raw trace/symmetry/regression error was
2.80876398813e-15; the largest raw/curvature gauge error
was 4.60643896912e-16; both limits are 1e-11. H/J Hermiticity,
eigensystem residuals, orthonormality, filled/empty occupations and real-label
checks passed. Absorptive Hermiticity defects were zero in direct matrix norm.
The ordered lower/upper and upper/lower terms were each nonzero and separately
matched the brute-force trace. Input guards rejected eta=0, omega=0, invalid
occupations and a non-Hermitian H. The immutable freeze rejected a changed payload.

The two periodic controls each had direct gap 2.8 on the N=12 grid. Their
eigenvalues agreed; optical tensors transposed under orientation reversal,
the longitudinal target was even and Hall target odd. Curvature was odd while
the other channels were even. These were tiny pointwise symmetry diagnostics,
not an integrated response dataset sweep or optical-weight identity test.

The actual existing Q1 N=8 smoke matched saved raw labels; the DC sixteen-row
smoke passed its unchanged gates; both Xiang response routes matched their
three previously exposed raw-control matrices at omega=0.37. These regression
checks do not transfer old coefficients into the optical experiment. Actual
common function identities and transitive boundaries passed; injected indirect
geometry and benchmark imports were detected.

The following entries summarize the numerically dominant channels. They are
observations from the full six-column solves, not a supplied coefficient model.
The largest absolute coefficient on the other columns was 2.69643853106e-15; all
48 values are retained, with no zeroing or support-selection decision.

| E_lower | E_upper | omega | eta | y_L: g_xx coefficient | y_H: Omega_xy coefficient |
|---|---|---|---|---|---|
| -1.2 | 1.2 | 0.8 | 0.12 | 0.139956231919 | -0.0418926112004 |
| -1.2 | 1.2 | 2.2 | 0.12 | 5.30771897697 | -2.64025815858 |
| -1.7 | 1.7 | 1 | 0.12 | 0.0917154082614 | -0.0247989874736 |
| -1.7 | 1.7 | 3.1 | 0.12 | 3.91769949155 | -1.94919623123 |

Freeze chronology (UTC): CONVENTIONS_FREEZE.json at 2026-10-18T04:44:49.855711+00:00; LOCAL_DESIGN_FREEZE.json at 2026-10-18T04:44:49.871356+00:00; PERIODIC_CONTROL_FREEZE.json at 2026-10-18T04:44:49.885097+00:00. The first raw label was evaluated at
2026-10-18T04:44:49.888464+00:00. Thus all design/convention records preceded raw labels, including
the fixed-jet control. events.jsonl records their original hashes and times.

## MEASURED — resource accounting and preservation

The single child command consumed 3.910650399979 scientific/test
wall seconds including startup and imports. Unittest's internal timer was
0.336 seconds. The predeclared timeout was 7.5 seconds, below the 8-second
command cap, and task consumption is below 10 seconds. Two numerical threads,
one Windows Job worker; observed peak memory 80134144 bytes
(memory limit advisory). AI usage is unavailable, not fabricated.

The append-only ledger moved from 584.184220000154
to 588.094870400133/600 seconds, with
11.905129599867 project seconds remaining. There is
no clock reset; unused task allowance is not authorization to continue.
No dependency was installed. Python 3.13.1, NumPy 2.2.2 and SciPy 1.15.3 were
available; versions.json and command.json preserve the actual environment.

All 2116 earlier outbox files are byte-identical. Previous task
consumption, scientific acceptance, branches, Xiang state and final exposures
are preserved. The ledger gained exactly one STARTED and one PASSED event and
is reconciled. Current optical calibration probes are recorded as exposed;
they cannot be called fresh final tests in a later task.

Git HEAD remains edca66cc4f58d46df071b1d411eeab4a939c902a on
feature/two-band-workflow. Earlier uncommitted Xiang changes remain intact.
code_changes.diff is relative to the actual pre-task checkout; the separately
saved Git HEAD diff includes those earlier changes and is labeled accordingly.
Current changes are uncommitted. No GitHub push or merge occurred. The executed
source hashes still match; only administrative documentation/state/packaging
was completed after the test.

The packet contains exact code/tests, raw arrays and dataset shape/dtype/hash
metadata, all requested CSV diagnostics, frozen designs, source restrictions,
commands, combined stdout/stderr, versions, import audit, state, full cumulative
ledger and a manifest. REPRODUCTION.md records the command actually executed;
it is not an invitation to repeat a completed task under the remaining allowance.

## UNVERIFIED — scientific limits and next action

This is a four-spectrum coefficient table with algebraically full-rank local
probes. It does not establish a continuous energy function, the correctness of
any external published formula, global uniqueness over arbitrary Hamiltonians,
continuum convergence, a finite-eta sum rule, or predictive accuracy on new
Hamiltonians. The general raw API is exercised here only in the authorized
two-band sector. Optional optical/Liouvillian physical equivalence is unverified
and was not needed for the required current-trace control. No source-answer
comparison or subsequent learning task ran.

Missing required gates: none. Proposed next action: online review of the raw
tensor conventions, frozen design and measured coefficient tables; any later
function-learning experiment needs a separate scoped task and budget. Stop
after this return.
