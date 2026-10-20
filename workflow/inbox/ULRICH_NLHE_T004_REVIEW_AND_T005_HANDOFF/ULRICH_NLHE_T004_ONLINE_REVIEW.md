# ULRICH_NLHE_T004 — Independent online review

## Decision and scope

**ACCEPT CHECKPOINT — the structural-identifiability and integration-by-parts audit, including its negative finding for the original 19-coefficient parameterization.**

The local result remains `UNDERDETERMINED_BASIS`. This review does not replace that result with a claim that 19 coefficients are identifiable. It accepts the audit as complete and identifies an explicit 11-coordinate representative of the same tested structural span. Whether this span contains the microscopic Hall response is still untested.

No new raw Kubo calculation, response regression, or physical eigensolve was performed during this online review. The review recalculated ranks, tensor maps, and divergences from saved arrays. It did not execute the local test suite.

## 1. Main result: 19 named tensors, 11 independent combinations

The return contains four periodic geometry datasets (two Hamiltonians, U1/U2, each at N=64/96), two combined-grid designs, and 18 local fixed-spectrum designs. The latter use three energy anchors, two finite-difference steps, and full/first-half/second-half probe banks. Every one of these 24 matrices has numerical rank 11 under the prescribed RMS scaling and relative singular-value threshold 1e-10. This review independently reproduced all 24 ranks and singular spectra.

At the finer local derivative step 0.0005, the original 19-column matrices have retained-subspace condition numbers 5.66319, 6.12076, and 5.79027 at the three anchors. The specifically named 11-column canonical representatives have scaled condition numbers 4.20260, 5.05873, and 4.26746 on the full banks. These are different condition-number definitions; the review does not conflate them.

The eight dependencies were also established by tensor-index algebra and tested on synthetic primitives. They are not deductions from a small singular value alone. For Hall-projected tensors they are:

- G2 = -G1/2;
- G5[-] = -G4[-]/2 and G5[+] = -G4[+]/2;
- O2 = (2/3) O1;
- O4[-] = (2/3) O3[-] and O4[+] = (2/3) O3[+];
- D2[-] = -D1[-]/2 and D2[+] = -D1[+]/2.

A canonical representative is:

`G1, G3, G4[-], G4[+], G6[-], G6[+], O1, O3[-], O3[+], D1[-], D1[+]`.

This is a choice of coordinates in a candidate space, not selection of the physically active terms. None of these 11 coefficients has yet been measured from nonlinear Hall labels.

### Why the dependencies are exact

For any symmetric rank-two tensor S and vector w, let

\[
T^{a;bc}=w_a S_{bc},\qquad
U^{a;bc}=(w_bS_{ac}+w_cS_{ab})/2.
\]

The combination T+2U is fully symmetric. The accepted Hall projector annihilates fully symmetric rank-three tensors, so P_H U=-P_H T/2. The same argument works for the three-index cyclic derivative of a symmetric metric. The curvature relations follow from its antisymmetry in two dimensions.

For example, c1*G1+c2*G2=(c1-c2/2)*G1. Additional data cannot determine c1 and c2 separately while those two columns remain exact multiples. Only their combination can be learned. LASSO, splines, and neural networks do not remove that mathematical ambiguity.

The canonical mapping reconstructed every saved scalar design to a maximum absolute error of 2.22e-16. Full saved tensors also obey the map. This verifies that the reduction preserves the supplied span rather than discarding poorly fitting terms.

## 2. Necessary independence is not response completeness

The audit asked whether structures can be separated, not whether they reproduce the response. An independent basis can still omit a needed term. Its rank cannot establish that

\[
y_{\rm Kubo}=\sum_{a=1}^{11}c_a(\xi_-,\xi_+)\Phi_a
\]

holds. No local-jet Kubo labels were computed in T004, and none of the saved periodic Kubo labels was fitted to the candidate columns.

A fixed-energy response-span test is the next decisive step. It must permit the possibility that the chosen geometric representation is incomplete for the particular unreduced local Kubo kernel. Failure would not automatically contradict a published formula that is only equivalent after integration by parts.

## 3. Geometry accuracy and independence

The source inspection confirms that the new geometry module uses nondegenerate spectral projector derivatives and includes the virtual interband term in the band Hessian. Its scalar geometric derivatives use centered differences of g and Omega, not raw numerical eigenvectors. The new rank and divergence modules contain no Kubo-label or learning imports.

The local records report maximum normalized residuals of 8.16e-16 for phase-gauge invariance, 4.72e-15 for constant orbital covariance, and 1.45e-15 for interband/projector metric agreement. These pointwise backend checks were inspected, not re-evaluated through a Hamiltonian solver online.

The review independently rebuilt all four complete candidate tensors from their saved primitive arrays. Those tensors agree with the returned construction. Derivatives of geometry retain finite-difference truncation error: the saved local steps 0.001 and 0.0005 differ by relative L2 1.06e-6 for dmetric and 7.45e-7 for dcurvature. They are not exact derivatives simply because the base metric passes a machine-precision identity.

## 4. Integration by parts is a separate equivalence

For each of six predetermined smooth periodic tensor-valued vector fields, the direct periodic divergence has a vanishing Brillouin-zone mean. This review reconstructed the fields and divergences from the saved primitives and recalculated all 192 component checks.

The largest absolute mean is 1.73e-18, while the largest pointwise divergence is 1.10494. Thus local expressions can differ appreciably while yielding equal integrals. The separately expanded product-rule expressions converge toward the direct differences, but centered differences do not satisfy an exact finite-mesh Leibniz rule.

No candidate was removed using an integrated equivalence. This is correct. In particular,

\[
\int C(\mathbf k)\partial_i V_i\,[dk]
=-\int (\partial_i C)V_i\,[dk]
\]

need not vanish. The six constant-prefactor tests cannot eliminate arbitrary unknown spectral-function multiples. Zero-temperature occupation steps also require distributional/boundary care if they appear inside integration-by-parts manipulations.

## 5. Raw-label evidence and prior status

The eight cached N64/N96 raw Hall arrays still satisfy `hall=(2/3)*(yxx-xxy)` exactly in the stored arithmetic. Their norms, means, and cancellation indices were independently recalculated. They are finite, locally nonzero, and sign-changing. The small signed Brillouin-zone mean is not a reason to reject a local coefficient-tomography experiment.

T003's original `INCONCLUSIVE_INTEGRATED_SIGNAL` classification is preserved. Its RMS-based signal gate is not retroactively changed. The source normalization remains provisional S8 unit-integral normalization; finite-temperature quadrature remains unvalidated. None of those issues is resolved by this rank audit.

## 6. Provenance and resources

Archive SHA-256: `78fdfa853280724efcd897ed0d1e4232c48acbd597121c6e8442d444f9b63163`.

Verified independently:
- ZIP CRC and 297 manifested payload files;
- all 183 entries in the executed-source manifest and the prospectively frozen additional batch driver;
- 172 protected earlier scientific files available in the packet;
- grammar freeze hash, old-ledger byte prefix, and four terminal command records;
- 24 rank matrices, four primitive-to-tensor constructions, 192 IBP component checks, and eight cached-response summaries.

The 4,561 historical output files referenced by the local preservation record were not all present and were not independently rehashed online. The distinction between inspected local preservation claims and independently available evidence is retained.

Five focused tests and 311 pipeline checks passed according to the logs. No numerical repair was recorded. One prospective batching adjustment combined unchanged stages to reduce startup overhead; it did not change the scientific settings or repeat completed computation.

Task numerical/test time: 56.976270800 s. Cumulative: 778.262500800/900 s. Remaining: 121.737499200 s. Maximum recorded worker RSS was 123,518,976 bytes (117.797 MiB), advisory memory limit. AI interaction usage is unavailable. These are not total workflow-time or cost measurements.

## 7. Proposed next step

The included `ULRICH_NLHE_T005` proposal uses the existing 192 local jets and the canonical 11-column map. It computes previously unmeasured raw Kubo labels, fits constant coefficients separately at the three fixed spectra, and tests a response-withheld half-bank and a second Hall tensor component. It does not perform an energy-function fit or symbolic search yet.

The proposal also uses the two saved finite-difference feature steps in a predetermined Richardson combination. This cancels the leading centered-difference error algebraically under smoothness; it is an estimated fourth-order feature backend, not an exact derivative or a fit to the desired response. No new band-grid calculation is needed.

No coefficients, signs, zero channels, or final geometric response formula are supplied to the local executor. Failure of response-span closure must be preserved, not remedied by adding terms within the same task.

Forwarding the new task authorizes only its bounded feasibility calculation. This review does not modify the live local repository or authorize a broader run.
