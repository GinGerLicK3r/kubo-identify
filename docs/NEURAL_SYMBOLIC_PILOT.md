# Neural symbolic regression pilot

Only PhySO ran. Sym-Q and MOSAIC-SR remain blocked by unavailable trained assets. No slides were updated.

## Method

Official PhySO 1.1.11: 64-unit recurrent policy, arithmetic trees (+,-,*,/), two trainable constants, dimensional constraints, maximum length 15, batch 128, two CPU threads, 175 seconds per channel. Inputs: five raw energies; no gaps or rational templates supplied. One seed.

Independent microscopic static interband Hall q2 pair labels at ONE fixed five-band projector geometry. Channels are Hessian sensitivity, slope sensitivity, and base response. This is neither full conductivity nor all-47 recovery. Labels were normalized by training RMS.

Train: 96 spectra; validation: 80 spectra; independently varied adjacent gaps [0.35,2.7], common offsets [-0.9,0.9]. Selected formulas were saved before testing on 160 spectra with gaps [2.8,4.5] and offsets [-4,4]. Thus held-out testing changes BOTH gaps and common energy shift; it does not test new geometry.

| Channel | Train relative L2 | Validation | Held-out | Search seconds |
|---|---:|---:|---:|---:|
| hessian | 4.07318e-15 | 4.17383e-15 | 4.14377e-15 | 4.85 |
| slope | 0.312685 | 0.272794 | 1.83293 | 175.74 |
| base | 0.469475 | 0.449633 | 0.758829 | 175.68 |

### hessian

Normalized formula: `1.04860179643128/(Egamma - Enu)`
Multiply by training RMS 0.015004515113988282 for original units.

### slope

Normalized formula: `0.185841508230056*(E4 + Enu)/(-Egamma + Enu)`
Multiply by training RMS 0.016236586843800294 for original units.

### base

Normalized formula: `-3.05837386069486 + (3.08226791409534*Egamma + Emu - Enu)/Emu`
Multiply by training RMS 0.026703132676548967 for original units.

The Hessian reciprocal-gap structure is recovered. Its fitted prefactor is geometry dependent, not a universal named-object coefficient. Slope and base expressions fail: do not treat them as identities. This bounded single-seed pilot does not establish a general failure of PhySO. It provides no evidence of beating the existing rational fit. The latter all-47 study has different assumptions and is not a matched comparison.

## Blocked methods

Sym-Q official commit 104a486070f615cd4fdb93a0e95adfd59625ee64: release v1.0 has no assets, repository has no checkpoints, v2 inference weight path is empty. README requires offline policy training on synthetic expression skeletons. Linked NeSymReS encoder weights are not a trained Sym-Q policy. https://github.com/EPFL-IMOS/Sym-Q

MOSAIC-SR: no implementation/checkpoint link found in paper or targeted searches. Same-name barcode super-resolution repository is unrelated. https://arxiv.org/abs/2609.20997

PhySO: https://github.com/WassimTenachi/PhySO

## Budget and artifacts

Authorized additional allowance: 1800 seconds, superseding 200. Ceiling raised from 1200 to 3000. Pilot used 372.989504 seconds including two preserved dependency-import failures. Cumulative 1564.843460; ceiling remaining 1435.156540. Of the new allowance, 1427.010496 seconds remain unspent. No additional experiment started.

Driver: scripts/run_physo_pilot.py. Frozen plan, availability audit, data, formulas and logs: workflow/work/Q2_PHYSO_PILOT/. Runner PASSED means process completion, not scientific acceptance. All test seeds are now exposed.
