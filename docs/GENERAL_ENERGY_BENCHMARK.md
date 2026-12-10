# General energy-weight benchmark

## Conclusion

The expanded hybrid is more expressive than affine-ratio and fixed-D linear-numerator fits. It recovers squared/quartic gaps, products of denominator factors, and a broadened resonance in this synthetic benchmark. A general polynomial-rational search also recovers every noiseless main rational case. The hybrid is not universally better: transferring the wrong factor fails on a separately frozen quartic-pole challenge. Neither rational-only method discovers an exponential exactly. No actual photocurrent calculation or full geometric-response recovery is performed here.

## What was tested

Inputs are three raw band energies, centered by their mean. Independent coordinates are the first two centered energies divided by 3, avoiding the linear dependency among all three. D=Egamma-Enu is TRANSFERRED from the previous PhySO result; it is not newly learned on these targets. Define S=Emu-Egamma and U=Emu-Enu for reporting only.

Seven main synthetic targets: U/D, 1/D^2, U^2/D^4, 1/(D*S), (U+2D)/(D^2*S^2), 1/[(D-1.5)^2+0.25], and exp(-D)/D^2. These deliberately test model classes, not unknown physics. The scalar resonance is merely an algebraic proxy and has no claim to being a complete optical response.

Models: affine numerator/affine denominator (implicit SVD initialization plus nonlinear output refinement); fixed learned D and linear numerator (OLS); expanded hybrid P_degree<=3/[D^p Q_degree<=2], p<=4 and total denominator degree<=4; general rational P_degree<=3/Q_degree<=4 without D. The expanded hybrid tries 48 structures, general rational 20, and the restricted models 1. Unequal search counts and timings are recorded, so this is not an equal-candidate comparison. General rational fitting uses an implicit homogeneous SVD and is not an optimized state-of-the-art baseline; noise comparisons are implementation-specific.

This experiment performs no new neural training. It tests the usefulness and limits of a previously learned denominator within algebraic model search. It cannot establish that a neural network beats ordinary rational regression.

Three training seeds use 160 training and 100 validation spectra each. Adjacent gaps are 0.6..2.4, with common offsets -1..1. Noise is independent Gaussian with RMS 0.1% of training/validation label RMS. All final errors compare predictions against CLEAN target functions. Models are chosen within 10% of the best validation error (floor 1e-9), then by parameter-count-plus-power complexity. Final models are frozen before final tests.

The fresh final audit uses 300 spectra per split: large gaps 2.7..4.2, small gaps 0.2..0.5, plus in-range gaps and common shifts. No refitting. Exact symbolic recovery is checked after freezing by rationalizing successful noiseless coefficients (max denominator 10000) and exact symbolic cancellation against the synthetic truth. The original benchmark and fixed-denominator fitting correction are preserved. The corrected run used initial exposed tests; all main results below use a new final audit.

## Final results

Median errors over three seeds; errors below are relative L2, not percentages.

| Case | Noise RMS | Method | Larger-gap error | Smaller-gap error | Exact recoveries /3 |
|---|---:|---|---:|---:|---:|
| simple | 0.0 | affine_ratio | 6.54348e-16 | 1.5177e-15 | 3 |
| simple | 0.0 | single_D_linear | 4.62083e-16 | 1.66588e-15 | 3 |
| simple | 0.0 | expanded_hybrid | 4.62083e-16 | 1.66588e-15 | 3 |
| simple | 0.0 | general_rational | 6.54348e-16 | 1.5177e-15 | 3 |
| simple | 0.001 | affine_ratio | 0.000209261 | 0.00191765 | 0 |
| simple | 0.001 | single_D_linear | 0.000175817 | 0.00113049 | 0 |
| simple | 0.001 | expanded_hybrid | 0.000175817 | 0.00113049 | 0 |
| simple | 0.001 | general_rational | 0.000306268 | 0.00239743 | 0 |
| squared_gap | 0.0 | affine_ratio | 0.760404 | 17.6957 | 0 |
| squared_gap | 0.0 | single_D_linear | 3.03148 | 0.578195 | 0 |
| squared_gap | 0.0 | expanded_hybrid | 2.38382e-16 | 2.25755e-16 | 3 |
| squared_gap | 0.0 | general_rational | 2.90189e-16 | 4.44389e-15 | 3 |
| squared_gap | 0.001 | affine_ratio | 0.756874 | 19.8634 | 0 |
| squared_gap | 0.001 | single_D_linear | 3.02985 | 0.578243 | 0 |
| squared_gap | 0.001 | expanded_hybrid | 1.70747e-05 | 1.70747e-05 | 0 |
| squared_gap | 0.001 | general_rational | 0.00081255 | 0.0151482 | 0 |
| quartic_gap | 0.0 | affine_ratio | 1.18795 | 3.90173 | 0 |
| quartic_gap | 0.0 | single_D_linear | 4.46836 | 0.654569 | 0 |
| quartic_gap | 0.0 | expanded_hybrid | 1.20108e-15 | 2.03715e-14 | 3 |
| quartic_gap | 0.0 | general_rational | 1.01545e-15 | 1.69883e-12 | 3 |
| quartic_gap | 0.001 | affine_ratio | 1.18784 | 5.40228 | 0 |
| quartic_gap | 0.001 | single_D_linear | 4.46638 | 0.654465 | 0 |
| quartic_gap | 0.001 | expanded_hybrid | 0.00145351 | 0.01672 | 0 |
| quartic_gap | 0.001 | general_rational | 0.152717 | 0.853281 | 0 |
| two_factors | 0.0 | affine_ratio | 1.10516 | 12.6625 | 0 |
| two_factors | 0.0 | single_D_linear | 2.20735 | 0.566082 | 0 |
| two_factors | 0.0 | expanded_hybrid | 4.57673e-16 | 2.47407e-15 | 3 |
| two_factors | 0.0 | general_rational | 7.04285e-16 | 2.83459e-15 | 3 |
| two_factors | 0.001 | affine_ratio | 1.10741 | 23.0474 | 0 |
| two_factors | 0.001 | single_D_linear | 2.20637 | 0.566123 | 0 |
| two_factors | 0.001 | expanded_hybrid | 0.000349316 | 0.00121445 | 0 |
| two_factors | 0.001 | general_rational | 0.000670044 | 0.0151444 | 0 |
| two_squared_factors | 0.0 | affine_ratio | 5.59315 | 7.27033 | 0 |
| two_squared_factors | 0.0 | single_D_linear | 16.3963 | 0.849595 | 0 |
| two_squared_factors | 0.0 | expanded_hybrid | 1.08482e-15 | 1.70281e-14 | 3 |
| two_squared_factors | 0.0 | general_rational | 7.47916e-16 | 2.90722e-13 | 3 |
| two_squared_factors | 0.001 | affine_ratio | 5.58668 | 24.5448 | 0 |
| two_squared_factors | 0.001 | single_D_linear | 16.3927 | 0.849607 | 0 |
| two_squared_factors | 0.001 | expanded_hybrid | 0.00126907 | 0.0308254 | 0 |
| two_squared_factors | 0.001 | general_rational | 1.62496 | 0.481026 | 0 |
| broadened_resonance | 0.0 | affine_ratio | 7.01365 | 2.67328 | 0 |
| broadened_resonance | 0.0 | single_D_linear | 8.5163 | 1.30894 | 0 |
| broadened_resonance | 0.0 | expanded_hybrid | 3.41711e-15 | 4.57629e-15 | 3 |
| broadened_resonance | 0.0 | general_rational | 3.41711e-15 | 4.57629e-15 | 3 |
| broadened_resonance | 0.001 | affine_ratio | 7.01591 | 2.67439 | 0 |
| broadened_resonance | 0.001 | single_D_linear | 8.51739 | 1.31198 | 0 |
| broadened_resonance | 0.001 | expanded_hybrid | 0.000220496 | 0.000115623 | 0 |
| broadened_resonance | 0.001 | general_rational | 0.000220496 | 0.000115623 | 0 |
| exponential_control | 0.0 | affine_ratio | 16.0522 | 6.9418 | 0 |
| exponential_control | 0.0 | single_D_linear | 51.8765 | 0.722906 | 0 |
| exponential_control | 0.0 | expanded_hybrid | 0.00993296 | 0.000187629 | 0 |
| exponential_control | 0.0 | general_rational | 0.00411644 | 0.00263178 | 0 |
| exponential_control | 0.001 | affine_ratio | 16.027 | 6.66666 | 0 |
| exponential_control | 0.001 | single_D_linear | 51.8644 | 0.722934 | 0 |
| exponential_control | 0.001 | expanded_hybrid | 1.24571 | 0.0171203 | 0 |
| exponential_control | 0.001 | general_rational | 1.24571 | 0.384306 | 0 |

All six main rational targets are recovered exactly in 3/3 noiseless runs by both expanded hybrid and general rational search. The worst larger-gap error among noiseless hybrid rational runs is 1.25e-14. Small-gap tests are more sensitive; their full errors are in the table.

## Explicit transferred-factor failure

After the main results, a separate challenge was frozen without changing any algorithm parameters: 1/S^4, where S is different from transferred D. It uses new spectra with all seeds offset by 170000. This challenge was added to test a suspected limitation, not to retune a model.

| Noise | Method | Median larger-gap error | Exact recoveries /3 |
|---|---|---:|---:|
| 0.0 | affine_ratio | 34.4052 | 0 |
| 0.0 | single_D_linear | 72.4804 | 0 |
| 0.0 | expanded_hybrid | 1.93285 | 0 |
| 0.0 | general_rational | 4.67391e-15 | 3 |
| 0.001 | affine_ratio | 34.4121 | 0 |
| 0.001 | single_D_linear | 72.5194 | 0 |
| 0.001 | expanded_hybrid | 4.88401 | 0 |
| 0.001 | general_rational | 4.88401 | 0 |

The hybrid residual denominator is limited to degree 2; multiplying it by powers of the wrong transferred D cannot represent 1/S^4 within these degree bounds. General rational degree 4 can and recovers it noiselessly. Under noise both searches can select unstable extrapolants. Extending the hybrid to discover multiple reusable factors is a future task, not a demonstrated capability.

## Practical interpretation

Use the expanded hybrid when independent evidence supports reusable denominator factors: it reduced noisy extrapolation errors substantially on the tested squared-gap cases. Keep general rational search as a competing model, especially when new poles may appear. For exponential weights, occupations or other nonrational dependence, expand the function grammar or supply justified known factors. Actual photocurrent validation needs independent frequency-dependent microscopic labels and appropriate treatment of resonance/occupation factors.

## Evidence and accounting

New accounted runtime is 7.197285 seconds including the corrected rerun and fresh audit. Project cumulative use is 2156.892450/3000 seconds; 843.107550 remain. Fast runtime reflects small linear algebra problems and reuse of the learned factor, not new neural training. No slides were updated.

Source: scripts/benchmark_general_energy.py, scripts/audit_general_energy.py, scripts/challenge_general_energy.py. Plans: workflow/work/GENERAL_ENERGY_BENCH/. Frozen corrected models and formulas: workflow/work/GENERAL_ENERGY_BENCH_V2/bench-02/. Final main metrics: workflow/work/GENERAL_ENERGY_AUDIT/audit-01/. Challenge: workflow/work/GENERAL_ENERGY_CHALLENGE/challenge-01/. All test seeds are now exposed.
