# Four method stages and four observable benchmarks

This repository learns energy-dependent coefficients multiplying supplied
quantum-geometric structures. Its common representation is

\[
Y_a(H,k;z)=\sum_j G_{aj}(H,k)\,C_j(z),
\]

where independent microscopic calculations produce the labels \(Y\), numerical
projector geometry produces \(G\), and the learner estimates the coefficient
functions \(C\). The structures and the definition of the response remain inputs.
The present code does not autonomously derive an arbitrary Kubo formula or prove
an identity for every noncrossing two-band Hamiltonian.

The four method stages describe increasing flexibility and, in the last stage,
additional physical information. The four observables are separate benchmarks.
They are not four equally difficult tests of a single fitted model.

## Method progression

| Stage | What is supplied and learned | Improvement and limitation | Implementation |
|---|---|---|---|
| **1. Supplied-library LASSO and OLS** | Supply energy/geometric candidate products; LASSO selects support and OLS refits constants. | Establishes the independent-label pipeline and a sparse baseline. Recovery depends on the correct functional forms being present in the library. | [Sparse baseline](../src/qgeom/discovery/sparse_baseline.py), [solvers](../src/qgeom/discovery/sparse_solvers.py), [Q1 fit](../src/qgeom/benchmarks/q1_two_band/q1_fit.py) |
| **2. Smooth/neural coefficient learning** | Supply geometric channels and allowed spectral inputs; learn coefficient values/functions using tomography, splines or neural models. | Relaxes the prescribed energy shape. Varying geometry at matched spectra improves identifiability; smoothness and coverage improve interpolation. A low response error alone does not guarantee correct individual coefficients. | [Tomography](../src/qgeom/discovery/tomography.py), [smooth coefficients](../src/qgeom/discovery/smooth_coeff.py), [Q1 functional models](../src/qgeom/benchmarks/q1_two_band/q1_function_model.py), [DC continuous fit](../src/qgeom/benchmarks/mitscherling_dc/mits_dc_continuous_run.py) |
| **3. Bounded symbolic/rational identification** | Supply coefficient samples and a bounded search grammar or polynomial degrees; search for compact numerical expressions. | Converts some learned functions into interpretable formulas. Optical rational fitting succeeded after arithmetic-expression search failed; the analogous Ulrich nonzero-channel search failed. This is not unrestricted symbolic discovery. | [Expression trees](../src/qgeom/discovery/expression_trees.py), [rational reconstruction](../src/qgeom/discovery/rational_reconstruction.py), [optical distillation](../src/qgeom/benchmarks/optical_tensor/symbolic_distillation.py) |
| **4. Construction-informed spectral fitting** | Supply propagator-derived spectral factors and a justified pole envelope; fit bounded numerator coefficients and test frozen predictions. | Conditions the harder nonlinear reconstruction by encoding physical denominator structure. It uses more prior information than stage 3; it does not repair the failed experimental stabilized solver. | [Spectral representation](../src/qgeom/discovery/spectral_ir.py), [factors](../src/qgeom/discovery/spectral_factors.py), [Ulrich structured fit](../src/qgeom/benchmarks/ulrich_nlhe/structured_spectral_run.py) |

## The four observables

| Observable and response implementation | Main result and method | Evidence and scope |
|---|---|---|
| **Q1 reduced static interband kernel**: [raw evaluator](../src/qgeom/benchmarks/q1_two_band/q1_kernel.py), [adapter](../src/qgeom/benchmarks/q1_two_band/observable.py) | The 12-candidate sparse baseline selects `[0,3,7]`, with coefficients approximately `(1,-1,-1)`. Frozen H7/H8 relative response errors are **0.0801% / 0.1007%**. Subsequent spline and validation-selected local MultKAN experiments learn coefficient functions. | [Sparse fit](../workflow/outbox/Q1_2B_T005/report.md), [frozen test](../workflow/outbox/Q1_2B_T006/report.md), [functional comparison](FUNCTION_COMPARISON.md), [identifiability pilot](ISOSPECTRAL_IDENTIFIABILITY.md). This is the specified first momentum derivative of a reduced kernel. The initial MLP failed its accuracy goal; two additional MultKAN seeds failed a coefficient diagnostic. |
| **Mitscherling longitudinal DC**: [raw response](../src/qgeom/observables/dc_conductivity.py), [adapter](../src/qgeom/benchmarks/mitscherling_dc/observable.py) | Projector features, local coefficient tomography, input selection and positive smooth splines learn three intraband/interband weights. The final continuous fit gives **0.205864%** equal-block RMS and **0.384592%** worst-block error on ten fresh M9/M10 blocks. | [Continuous coefficient report](CONTINUOUS_COEFFICIENT_FUNCTIONS.md), [T003R3 return](../workflow/outbox/MITS_DC_T003R3/report.md). Fixed temperature `T=0.15` and broadening `Gamma=0.18`; earlier bias and transfer failures remain recorded. |
| **Absorptive optical tensor**: [raw response](../src/qgeom/observables/optical.py), [adapter](../src/qgeom/benchmarks/optical_tensor/observable.py) | Recover two metric/Berry-curvature coefficient functions from raw spectral coordinates. Bounded rational fits of degree `(3,4)` pass reserved spectral, jet and periodic-model checks; the worst periodic response error is approximately **7.81e-10**. | [Symbolic discovery report](OPTICAL_SYMBOLIC_DISCOVERY.md), [return](../workflow/outbox/OPTICAL_SYMBOLIC_T001/report.md). Fixed `eta=0.12`; numerical coefficients are not an exact symbolic proof. This target excludes completion by intraband, Drude and contact terms. |
| **Ulrich nonlinear DC Hall**: [raw response](../src/qgeom/observables/nonlinear_dc.py), [Hall projection](../src/qgeom/benchmarks/ulrich_nlhe/hall_projection.py) | Tomography identifies 11 independent channels from 19 supplied channels: eight nonzero and three numerical zeros. Structured spectral fitting, followed by a separate cache repair, passes 32 reserved spectra and 132 new-geometry blocks; the latter maximum relative error is approximately **1.70e-10**. | [Cache repair](ULRICH_NLHE_CACHE_REPAIR.md), [reserved spectra](ULRICH_NLHE_RESERVED_SPECTRA.md), [new geometry](ULRICH_NLHE_NEW_GEOMETRY.md). Fixed `T=0`, `mu=0`, `Gamma=0.18`, provisional S8 normalization. The original cache failure, free-rational failure and T007R solver failure remain preserved. Integrated continuum conductivity is unvalidated. |

The percentages above measure different benchmark responses and test sets; they
are not a leaderboard. Earlier exposed Hamiltonians are never relabeled as fresh
holdouts. The finite-sample orbital-moment work is a separate, later research
branch with its own review status, not a replacement for one of these four.

## Shared code and working examples

The [code guide](CODE_GUIDE.md) explains the existing generic interfaces and array
contracts. Microscopic labels, geometry, learning and verification are separate
modules. No new framework refactor is needed to expose this progression.

```sh
python -m pip install -e ".[functional]"
python -m qgeom demo all
```

The five deterministic software demos are `q1`, `dc`, `sparse`, `function` and
`rational`. They exercise reusable components; they do not replay the four full
scientific experiments. All five demos and both saved-evidence readers passed
from a Git-only export in the [publication check](../workflow/outbox/QGEOM_EXAMPLES_PUBLICATION_20261021/report.md).
The earlier 28-test core result is also recorded. This documentation publication
reuses those results because the numerical source is unchanged.

Historical Q1 neural/MultKAN code needs both optional dependency groups
`.[functional,neural]`. SymPy is optional for rational fitting, but the historical
post-fit symbolic cancellation/factoring requires it. Dependency availability
does not authorize rerunning a closed research ticket.

The repository contains source, configurations and compact reports/metrics.
Large raw caches and duplicate return archives remain local; a clean checkout is
not advertised as a complete replay of every historical fit. Frozen formula
artifacts, where published, are numerical results within their recorded domains.

Published optical coefficient specifications are [CL](../workflow/outbox/OPTICAL_SYMBOLIC_T001/candidate_CL.json)
and [CH](../workflow/outbox/OPTICAL_SYMBOLIC_T001/candidate_CH.json), with their
[discovery freeze](../workflow/outbox/OPTICAL_SYMBOLIC_T001/OPTICAL_SYMBOLIC_T001_DISCOVERY_FREEZE.json).
They can be loaded with `SymbolicCandidate.from_spec(spec)` and evaluated on
allowed `Delta, omega` coordinates without the original coefficient table.

Ulrich's [channel records](../workflow/outbox/ULRICH_NLHE_T007S/channels/)
contain eleven `result.json` files and eight nonzero `model.json` files in the
[canonical channel order](../workflow/outbox/ULRICH_NLHE_T006/feature_reconstruction.json).
Channels `01`, `04` and `05` are the explicitly recorded numerical zeros;
an arbitrary missing file must not be interpreted as a zero coefficient.
The nonzero models are inputs to `predict_factored(model, coordinates)` using
`xi_minus, xi_plus`. The [candidate freeze](../workflow/outbox/ULRICH_NLHE_T007S_CACHE_REPAIR/STRUCTURED_CANDIDATE_FREEZE.json)
and [replay checks](../workflow/outbox/ULRICH_NLHE_T007S_CACHE_REPAIR/candidate_replay_checks.json)
identify the models preserved through the cache repair. Freeze records also
reference omitted historical artifacts; their inclusion is not a claim that
the whole training and response-cache workflow is bundled.

The [midway report](../output/pdf/qgeom_midway_report_neurips_2026_10_22.pdf)
presents the research progression and figures. Consult [live state](../workflow/state.json)
and the [cumulative ledger](../workflow/budget_ledger.csv) before any new scientific
work. The colleague's momentum-expansion implementation remains on its separate
branch; our reproduction report is a separate audit, not a fifth framework stage.
