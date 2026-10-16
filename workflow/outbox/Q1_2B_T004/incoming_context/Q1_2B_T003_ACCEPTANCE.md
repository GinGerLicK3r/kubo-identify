# Online decision — Q1_2B_T003

Decision: **ACCEPT CHECKPOINT** — Stage 3 frozen-model transfer within the prescribed two-band static first-order-q scope.

Reviewed return: `Q1_2B_T003_return.zip`, SHA-256 `b68ca1f8d5f4f799c6d895f314ce6a59080a449d318d3ab235e02ab5eab0111e`.

Accepted measured N=128 frozen-model pointwise relative L2 errors:
- Tmix (same geometry, combined scalar tilts): 0.649142%.
- Tani (new anisotropic geometry): 0.481475%.
- Tcoupled (new geometry with mixed scalar dispersion): 0.538411%.

The frozen fitted coefficients remained
`(1.0020463772245827, -1.0036633666786445, -1.0077150395439753)`.
No refitting occurred in Stage 3. All transfer cases are now exposed and may be used only as diagnostics for any later refined model, not as untouched tests after retuning.

The returned cumulative numerical/test/control subprocess total is 84.6217748000328 s under the retained 600 s project ceiling. This record is additive; it is not a replacement state or ledger.
