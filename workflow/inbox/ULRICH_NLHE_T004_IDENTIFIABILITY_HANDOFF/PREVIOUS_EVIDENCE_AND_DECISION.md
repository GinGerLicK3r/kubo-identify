# Source-grounded previous checkpoint

`ULRICH_NLHE_T003` returned `INCONCLUSIVE_INTEGRATED_SIGNAL`, and online review issued `HOLD FOR WEN'S SCIENTIFIC REVIEW` under a conservative signal-size rule. This does not mean the Kubo Hall tensor failed or the BZ mean did not numerically stabilize.

At N128, for \((\mathrm{U1},-2.90),(\mathrm{U1},-3.35),(\mathrm{U2},-3.05),(\mathrm{U2},-3.50)\):

```text
-0.004714247055
-0.003793631126
+0.000030505590
+0.003010999324
```

All four numerical quadrature/shift gates passed; none passed its separate resolved-nonzero signal gate (relative to 0.001×pointwise RMS). Local did not fit geometry or compare to the final Ulrich expression.

The T003 online review independently rehashed 367 archive-manifest entries and 178 source hashes, verified 24 saved grid arrays, and recorded cumulative resource usage **721.286230 / 900 seconds**.

The current T004 task is authorized because Wen approved proceeding to a **pointwise structural-identifiability and IBP audit**, rather than re-running integrated BZ convergence or changing source normalization.

### What remains unresolved

- provisional supplemental `A` normalization versus main text;
- finite-temperature Kubo quadrature (not addressed by T004);
- whether the proposed local geometric grammar spans the pointwise Hall kernel;
- whether the published integrated expression is in the same local representative or differs by BZ integration-by-parts terms;
- nonzero integrated signal under the *original* conservative criterion.

T004 must not claim to resolve these questions unless its limited audit logically does so.
