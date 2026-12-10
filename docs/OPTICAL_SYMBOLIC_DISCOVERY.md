# Independent optical symbolic discovery

OPTICAL_SYMBOLIC_T001 v1.0 completed **READY_FOR_REVIEW**. This is numerical
recovery of two independent scalar coefficient functions at fixed eta=0.12,
relative to the supplied six-channel structural basis and specified absorptive
interband kernel. It is not a proof of an exact identity, an eta-general formula,
or the full physical retarded conductivity.

The learner used only the hash-verified 736 TRAIN and 128 already-exposed
DEVELOPMENT tomography rows. It received raw Delta and omega, not a prescribed
energy weight, detuning coordinate, denominator or spline prediction. C_L and
C_H were fitted independently. They multiply g_xx and Omega_xy respectively;
the other five coefficients retain the TRAIN-defined numerical-zero baseline.

Each bounded arithmetic-tree search evaluated 12000 unique expressions. No tree
passed. The cap truncated the three-operation breadth; no exhaustive global
minimality claim is made. Each rational search completed all 35 prescribed
total-degree pairs with column-scaled SVD and at most two inverse-denominator
weighted refinements. Both selected candidates have numerator degree 3 and
denominator degree 4, with rank 24 in every solve. Their simplified ASTs have
30 and 24 arithmetic operations. All rejected candidates remain in the return.

The exact frozen AST/LaTeX files are `candidate_CL.json/.tex` and
`candidate_CH.json/.tex` in `workflow/outbox/OPTICAL_SYMBOLIC_T001/`.
Rational recognition is a bounded numerical approximation: for example, the
selected denominator contains the recognized constant `-10/96451`. This value
passed independent retesting; it is not evidence of an exact rational physical
constant and must not be silently replaced after final-test exposure.

| Test | C_L | C_H |
|---|---:|---:|
| TRAIN coefficient relative L2 | 6.77437e-10 | 6.77097e-10 |
| DEVELOPMENT coefficient relative L2 | 6.34201e-10 | 6.33970e-10 |
| DEVELOPMENT worst response relative L2 | 2.69759e-9 | 2.69760e-9 |
| Reserved spectral coefficient relative L2 | 6.24282e-10 | 6.24033e-10 |

After both formulas passed, an immutable discovery freeze preceded every reserved
read. All 192 spectral response blocks, 48 independent-jet blocks and 20 periodic
blocks passed the 1e-6 response criterion. Worst errors were 2.15155e-9,
1.80570e-9 and 7.80818e-10 respectively. OPT_F1/OPT_F2 used the prescribed 32x32
grids and five frequencies. These sets are now exposed permanently.

Thirteen synthetic/contract tests and four post-freeze existing Q1/DC/Xiang/optical
smokes passed. Pre-freeze smoke checks reused saved results to avoid regenerating
microscopic labels. The small raw smoke checks ran only after the prospective stages;
no full previous calibration was rerun. The task used 45.916013800073415 accounted
seconds, bringing cumulative consumption to 708.8632171001938/900 seconds.

## Generic API

```python
from qgeom.discovery.symbolic import SymbolicExpressionSearch, SymbolicCandidate

search = SymbolicExpressionSearch(domain_bounds={"s1": (0.3, 1.8), "s2": (0.4, 1.7)})
candidate = search.fit(
    raw_coordinates=train_coordinates,
    coefficient_values=train_values,
    development_coordinates=development_coordinates,
    development_values=development_values,
    name="coefficient",
    response_evaluator=response_gate,  # supplied by the benchmark
)
if candidate is not None:
    restored = SymbolicCandidate.from_spec(candidate.to_spec())
    prediction = restored.predict(new_named_coordinates)
```

The optional response callback receives `(train_prediction, development_prediction,
detailed)` and returns `finite` and development `maximum`, optionally additional
diagnostics. With no callback, acceptance covers coefficients/poles only and
cannot imply microscopic-response validation. `search.diagnostics` retains all
examined fits, `search.frontier` the four-objective frontier. SciPy supplies SVD;
already-installed SymPy supplies exact post-fit cancellation/factoring.

Searches in the budget-managed checkout must use the accounted runner. The return
contains the commands that were executed and exact source snapshots; it is not
authorization to replay completed stages. No analytical verification, new task,
retuning or GitHub push was performed or authorized.
