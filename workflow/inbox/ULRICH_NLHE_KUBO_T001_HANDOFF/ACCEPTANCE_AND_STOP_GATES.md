# T001 correctness gates and evidence protocol

| Gate | Requirement | Decision on failure |
|---|---|---|
| G0 source | Normalize source A or report unresolved ambiguity | BLOCKED_SOURCE_NORMALIZATION |
| G1 operators | Hermiticity of H, Hx, Hy, Hxx; finite gap | FAILED/BLOCKED with evidence |
| G2 spectral | Direct orbital resolvents vs independent spectral resolvent, rel error <=1e-10 or abs <=1e-11 near zero | STOP |
| G3 derivatives | dGR/deps from -GR^2 vs centered differences, observed O(step^2) trend; Hxx checked vs derivative of Hx | STOP |
| G4 vertices | b/c symmetry, correct `Hbc` contact, correct factor for `(x,x)`; negative tests detect omissions | STOP |
| G5 covariance | Constant orbital-U(2) conjugation and energy zero shift residual <=1e-10 | STOP |
| G6 null | Inversion-even control integrated response <=1e-10 times active-pointwise normalization (with absolute floor) | STOP |
| G7 finite T | If optional T=0.1 quadrature executed: GL96 vs GL128 relative <=1e-5 or abs <=1e-8; if not, mark incomplete (not fraud) | REPORT LIMITATION |
| G8 resources | Numerical ledger <=900 cumulative, <=60 additional, <=20/command | BUDGET_STOP |
| G9 source boundary | No geometry/final formula in raw label source; no fitting | STOP |

**Scale-aware residual:** for arrays u and v, use `||u-v||_2 / max(||u||_2,||v||_2,1e-11)` and also report unnormalized `||u-v||_inf`. Values near zero require absolute controls; never divide by vanishing integrated response.

**Separation:** A numerical agreement with an independently coded eigenbasis resolvent is an implementation check only. Do not claim independent derivation of source Keldysh Eq. (2) from microscopic Hamiltonian.

**No final-answer comparison in the return:** The online reviewer retains the paper's already-reorganized formula as the answer key for a *future* checkpoint after geometric discovery is frozen.

**Exposure and artifacts:** U1,U2,UI are calibration/exposed models. No final-Hamiltonian set is authorized in T001. An existing test family from Q1/Mitscherling/optical may not be reclassified as fresh.
