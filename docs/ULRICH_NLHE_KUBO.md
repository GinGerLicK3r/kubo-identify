# ULRICH_NLHE_KUBO_T001 return

**Status: READY_FOR_REVIEW for the T=0 raw-matrix backend only.**
This is numerical implementation evidence, not scientific acceptance, a verified
geometric identity, or a complete disorder-corrected nonlinear Hall calculation.

## Implemented

The generic NonlinearDCGreenFunction implements the ordered source Eq. (2)/S1
trace in a fixed orbital basis for arbitrary square Hermitian matrices. It uses
direct inverses, the complete input exchange, an analytic symmetric Hessian
contact vertex, and the existing RawObservable/PointState and EnergyQuadrature
interfaces. A separate optional second-derivative protocol preserves old models
and the existing derivative helper. The benchmark adapter contains only the
frozen trigonometric controls, configuration and correctness pilot.

The normalization gate was recorded before code execution. S8's unit-integral
spectral density is the explicitly provisional convention, while main/S1 print
a definition larger by pi^2. Both the scalar Lorentzian and the pi^2 diagnostic
passed. No compensating coefficient was fitted or asserted to repair the paper.
See SOURCE_NORMALIZATION_AUDIT.md for primary-source hashes and permitted access.

## Passing evidence

- Ten focused unit/model tests passed, including independent three-band scalar
  eigenbasis sums, input symmetry, same-input multiplicity, metadata, validation
  guards, and deliberate contact/exchange/operator-order mutations.
- Five fixed-point eigenbasis/raw comparisons passed across U1, U2 and UI;
  worst label relative error 1.29439e-14,
  absolute error 5.7554e-13; resolvent
  relative error 2.32137e-15.
- Six grid operator/eigenpair/gap checks passed; minimum sampled gap
  2.88. Energy and momentum derivative central
  differences showed error reduction ratios 3.9996
  to 4.0016 when halving the two frozen steps.
- Constant orbital-U(2) and common energy-zero-shift checks passed; worst
  relative error 1.25892e-14. No k-dependent
  basis-change covariance is claimed without transformed position vertices.
- Eleven prescribed T=0 grid/parameter rows were saved. Inversion-even UI has
  nonzero pointwise labels but integrated residual at most
  7.69755e-15, passing the scale-aware null gate.

## Material negative results and limitations

The optional finite-T run **FAILED its convergence gate**. GL96 versus GL128
has relative pointwise error 0.66206936 and absolute error
26.719782, far above 1e-5 or 1e-8. Finite-T quadrature is
therefore **not validated** at the authorized settings. GL64/96/128 results and
all failed residuals are retained. G7 explicitly allows reporting this limitation;
no order, interval, parameter, tolerance or model was changed to obtain success.

The BZ averages are strongly mesh sensitive. For U1 at mu=-2.90, gamma=0.18,
the mean changes from 4.8472753914 (N=12) to 0.4249118157 (N=20). Other active
conditions also change substantially. Thus converged integrated conductivities
are **not established**. No continuum order, physical material prediction or
clean-limit inference follows from these two coarse grids. Fixed-point algebra
agreement does not remove quadrature/mesh error.

The diagnostic eigendecomposition is an implementation check; it does not
independently derive the Keldysh starting equation. The normalized-source choice
remains conditional on S8. Vertex corrections, momentum-dependent self energy,
geometric identification, coefficient fitting and final-paper comparison were
outside this task and were not performed.

## Preservation and accounting

All 24 prior return archives and 407 unchanged preexisting files are
hash-preserved. Old ledger bytes are an unchanged prefix; four accounted
commands append their actual elapsed times. Existing QCNM gates, earlier
scientific state, frozen models and exposure history are preserved. U1/U2/UI
are calibration/exposed controls, not fresh final tests. No installs, subagents,
GPU/cloud, old numerical replay, push or merge occurred.

Task scientific/test use: **1.571949700010/60 seconds**.
Cumulative use: **710.435166800204/900 seconds**.
All commands were below 20 seconds, with two thread limits and one worker.
No scientific repair cycle was used. The process-level success of the finite-T
command is separately distinguished from its failed scientific convergence gate.

## Single proposed next step

Seek scientific review of the provisional normalization and this T=0 label
backend. If accepted, authorize a separate integration-convergence task to
address the observed BZ and finite-T failures before treating integrated values
as converged or opening geometric-discovery work. No next task was executed.

## API example

```python
# Review example for the existing RawObservable API; not auto-executed.
import json
from pathlib import Path
from qgeom.core.model import PointState
from qgeom.benchmarks.ulrich_nlhe.models import controls, momentum_grid
from qgeom.observables.nonlinear_dc import NonlinearDCGreenFunction

config = json.loads(Path("configs/ULRICH_NLHE_KUBO_T001.json").read_text())
model = controls(config)["U1"]
state = PointState(momentum_grid(12), {}, "U1", "calibration")
observable = NonlinearDCGreenFunction(output_axis="y", input_axes=("x", "x"),
    temperature=0., gamma=.18, chemical_potential=-2.90)
# A separately authorized, accounted execution would call:
# labels = observable.evaluate_pointwise(model, state, {})  # shape (12,12)
# metadata = observable.tensor_metadata()
# For this completed task, review execution/pilot-01/raw_labels.npz instead.
```
