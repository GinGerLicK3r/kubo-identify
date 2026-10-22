# Colleague Phase 1/2 code review

Reviewed source: `origin/feature/phu-phase2`, commit `82601666d111b70e87805df7a5553cbe5b177708`, in `tmp/colleague-phu-phase2-8260166/`. All source references below are relative to that checkout. This review made no changes to scientific source, frozen fits, or experimental settings. Numerical observations below were supplied by the reproduction driver owner; this review itself executed no numerical code.

## What is identified

Phase 1 identifies the pointwise real antisymmetric **q² Taylor coefficient of the reduced static interband kernel**, for q along x. The convention is the coefficient multiplying q², not the second derivative (`src/qgeom/observables/q_kernel.py:154`). Raw labels use eigenvector perturbation theory; projector geometry uses a separate recursion. They share Hamiltonian derivatives, but inspection found no direct insertion of the fitted geometry formula into labels. A literal finite-q implementation provides a useful separate numerical check. Algebraic parity built into kernel construction is not independent confirmation of the physical formula.

Phase 2 identifies **intraband numerator F^VV through q⁴**. Division by the energy difference squared yields a Laurent expansion of the reduced kernel through q² (`studies/phu/intraband/assemble.py:7`). This is not a q⁴ conductivity result. Neither phase establishes integrated conductivity; the reported intraband q⁻¹ behavior and velocity-zero exclusions require separate treatment before integration claims.

## Executed checks: interim record

The original suite ran 63 top-level test methods: 62 passed; `test_routes_agree` had six H1–H6, n=2 subtest failures, with relative errors approximately 3.46–5.71e-10 against the unchanged 1e-10 threshold. Thus the original suite did not pass completely. All six full-N=256 Hall cases reproduced the saved coefficients' predictions, with maximum relative error 3.45908e-14. The first N=256 intraband Z1 replay had maximum error 5.74987e-11; remaining intraband cases were ongoing when this note was written. The main reproduction report is the authoritative final results record. Accurate frozen-fit replay does not erase the finite-q route-check failure.

## Concrete implementation findings

| Finding and source | Risk and effect on saved evidence |
|---|---|
| **Fallback selection ignores acceptance.** `studies/phu/intraband/fit.py:53` computes validation acceptance, but line 60 unconditionally selects the pruned OLS fit. | A future failed candidate can be frozen as selected. Gate selection on acceptance and stop explicitly when none qualifies. This does not by itself invalidate existing fits whose saved validation errors pass. |
| **Fallback scope exceeds recorded amendment.** `studies/phu/intraband/fit.py:142` applies OLS fallback to any order, whereas `config.json:223` records the amendment after n=3,4 LASSO failures. | Restrict the fallback to the declared scope or explicitly document a further authorized amendment. This is a protocol/code mismatch, not evidence that every saved low-order fit used the fallback. |
| **Missing artifact silently becomes zero.** `studies/phu/intraband/assemble.py:64` treats any absent freeze as an identically zero channel. | Only the known n=0 imaginary-xy channel permits this interpretation. Missing required freezes should raise an error; known-zero channels should be explicit. Current assembly remains interpretable if all required nonzero freezes are present. |
| **Phase 1 fallback/documentation mismatch.** `studies/phu/q2_hall/fit.py:102` retries on `ArithmeticError` for both main and control, although its introductory description limits fallback to control. | Record which path produced each saved fit. This broad exception handling is a provenance risk, not a demonstrated prediction error. |
| **Study scripts overwrite outputs.** `studies/phu/q1_exact_geometry/study.py:34` writes unconditionally; `studies/phu/q2_hall/fit.py:127` writes freezes. | Full study reruns can replace historical evidence. Reproduction should load saved coefficients and write separate outputs, as the current driver does. |

The generic kernel also lacks explicit band-index and isolated-gap validation before perturbative energy denominators (`src/qgeom/observables/q_kernel.py:37`, `:138`). Add guards before broader reuse; the present gapped cases are not shown to be affected.

## Interpretation limits

The library supplies energy/geometry structure; this is coefficient identification within that library. Small numerical errors and nearby rational coefficients are not an analytical proof or proof of a unique representation. Both phases test pointwise kernels and a limited Hamiltonian family; grid density alone does not certify continuum or BZ-integration convergence. Previously evaluated held-out Hamiltonians are exposed, so this replay is reproduction, not new prospective generalization evidence. Preserve the original failures and distinguish the primary fits from later pruning diagnostics.
