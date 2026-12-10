# Separated, shift-invariant energy-weight discovery

## Outcome

Pure PhySO recovered the two derivative coefficient shapes. Its two selected base coefficients retain nonzero errors. A separately frozen hybrid, using the denominator discovered by PhySO and least-squares invariant linear numerators, recovered the coefficient tables and responses in all THREE tested channels to numerical precision. This is not a full 47-term or all-tensor recovery. No slides changed.

## Inputs and independence

Raw energies E_n enter through z_n=E_n-mean(E). No pairwise gaps, denominators or reference coefficient formulas were supplied to PhySO. Centering enforces common energy-shift invariance. Independent microscopic polarized static interband Hall q2 pair labels are regressed on a supplied named geometric dictionary at each spectrum. Pivoted QR chooses an independent basis. It is a different representation from the original 47-term basis.

Geometry fits use 80 contexts for each derivative channel and 1170 for the base channel. Fresh geometry tests use 24 contexts. Derivative ranks are 6 and 18; base rank is 577, with 248 nonzero coefficients grouped into 71 proportional energy functions. Pure PhySO tests the dominant group in each derivative channel and the two dominant base groups, selected using training magnitudes.

100 training and 80 validation spectra: adjacent gaps [0.35,2.7], energy-zero offsets [-0.9,0.9]. Held-out: 140 spectra with gaps [2.8,4.5] and offsets [-4,4]. Separate shift-only test adds shifts [-8,8] to validation spectra; gap-only test resets test offsets into the training range. The shift-only test is an invariance check on familiar gaps, not independent spectral generalization. Test arrays were not used by symbolic training. Formulas and hybrid weights were saved before test evaluation.

## Pure PhySO

Official PhySO 1.1.11 uses one 128-unit recurrent layer, batch size 128, a maximum of 31 tokens, six dimensionless constants, arithmetic operators only, a 270-second search allowance per group, and one seed per group. Constant optimization uses LBFGS. Derivative searches stopped early. Rationalization for successful candidates was frozen before test access (denominator limit 4000); raw and rounded errors are separately retained.

| Coefficient group | Validation | Gap-only | Shift-only | Combined | Selected contribution, new geometry |
|---|---:|---:|---:|---:|---:|
| hessian column 4 | 8.8866e-16 | 1.2271e-15 | 1.2744e-15 | 1.2055e-15 | 1.2038e-15 |
| slope column 3 | 8.007e-16 | 1.4786e-15 | 1.2691e-15 | 1.4718e-15 | 1.4158e-15 |
| base column 523 | 0.11867 | 0.041213 | 0.11867 | 0.041213 | 0.041213 |
| base column 261 | 0.058015 | 0.027588 | 0.058015 | 0.027588 | 0.027588 |

### hessian column 4

Geometric column: `Ω^{νγ}_{jk}`
Raw normalized PhySO formula: `-0.943188869359418/(-zgamma + znu)`
Multiply by training RMS `0.0441763765670446`.
Recovered physical coefficient: `1/(24*(zgamma - znu))`; rounded held-out relative error 1.01298e-15.
Hybrid coefficient: `1/(24*(Egamma - Enu))`.

### slope column 3

Geometric column: `Σ_{σ∉{ν,γ}} Re[Tr[e^{νγ}_i e^{γσ}_j e^{σν}_k]]`
Raw normalized PhySO formula: `0.943188869359418/(zgamma - 1.0*znu)`
Multiply by training RMS `0.1767055062681784`.
Recovered physical coefficient: `1/(6*(zgamma - znu))`; rounded held-out relative error 1.43914e-15.
Hybrid coefficient: `1/(6*(Egamma - Enu))`.

### base column 523

Geometric column: `spectator=4: Re[Tr[e^{νμ}_h e^{μγ}_i ∂_k e^{γν}_j]]`
Raw normalized PhySO formula: `0.450409207838501*z4/(znu*(-zgamma/znu + 1.05649071191052)) + 0.187219804319736`
Multiply by training RMS `1.1168302217660233`.
Hybrid coefficient: `-(E3 + 18*E4 - 19*Emu)/(54*(Egamma - Enu))`.

### base column 261

Geometric column: `spectator=3: Re[∂_iTr[e^{νγ}_j e^{γμ}_h e^{μν}_k]]`
Raw normalized PhySO formula: `zgamma*(-0.40445191417819/(zgamma - znu) - 0.640181983603634/z4)`
Multiply by training RMS `1.0742348158889579`.
Hybrid coefficient: `(14*E3 - 9*Egamma + 4*Emu - 9*Enu)/(54*(Egamma - Enu))`.

For the slope channel the second nonzero column is derivative_k Omega_ij with coefficient -1/[24(Egamma-Enu)]. These are coefficients of the supplied symmetrized geometric columns, in a derivative-probed response; they are not standalone complete conductivity formulas. The triple-loop column is preserved explicitly rather than being relabeled as a potentially different T tensor.

## Hybrid using the learned denominator

The reciprocal coefficient found by PhySO gives D=Egamma-Enu. We then hypothesize that each separated coefficient has the form (a0+sum_n a_n z_n)/D and fit the numerator coefficients by least squares. This linear-numerator/shared-denominator restriction is supplied by us and tested, not discovered by unrestricted PhySO. All 251 nonzero coefficients across the three channels are exported. No held-out refitting.

| Channel | Coefficient held-out relative L2 | Full channel response on fresh geometry | Nonzero coefficients |
|---|---:|---:|---:|
| hessian | 2.8311e-15 | 5.35629e-15 | 1 |
| slope | 3.16138e-15 | 4.27204e-15 | 2 |
| base | 2.1052e-15 | 1.4622e-15 | 248 |

All coefficients, including geometric column labels: [all_formulas.md](../workflow/work/Q2_PHYSO_VALIDATE/validate-01/hybrid/all_formulas.md). Raw machine-readable formulas, frozen weights, and both raw/rounded error metrics are in the same folder.

## Interpretation and limitations

Separation plus centering makes the inverse-gap channels easy for PhySO, but unrestricted base-function search still fails to achieve exact recovery. Sharing the discovered denominator is effective here. These changes were bundled with different hyperparameters and more training time, so this is not an ablation isolating the effect of centering or separation. The previous mixed slope pilot also probed a different derivative component. We do not claim a matched quantitative improvement on that scalar target.

The 251 coefficients are in a pivot-selected basis with explicit spectator bands, not the original compact 47-term representation. Only base, gamma-h slope and gamma-hi Hessian channels were tested. Other derivative/tensor channels, periodic full response, universal identities and analytic proofs remain untested in this experiment. Errors near machine precision are numerical evidence, not proof. Test seeds are now exposed.

## Budget and reproducibility

This task used 584.851705 seconds including a preserved syntax-error attempt. Project cumulative 2149.695165/3000 seconds; 850.304835 seconds remain. Computation stopped after the prescribed searches and validation; no need to spend the allowance for its own sake.

Drivers: scripts/prepare_physo_separated.py, scripts/train_physo_invariant.py, scripts/hybrid_physo_coefficients.py, scripts/validate_physo_invariant.py. Plans and raw evidence: workflow/work/Q2_PHYSO_SEPARATE, Q2_PHYSO_INVARIANT and Q2_PHYSO_VALIDATE. Earlier sparse, rational and failed PhySO results are preserved.
