# Neural coefficient-function pilot — Q1_2B_NN001

This is the 2026-10-16 extension explicitly requested after the sparse-model
documentation. It uses the same Q1_2B Kubo target. The sparse result and its PDF
are preserved as records of that earlier experiment.

## What is learned

Previously, LASSO selected among supplied factors such as `Sx/Delta`, `Sx`, and
`Sx*Delta`. Now a fully connected network receives only the raw spectral vector
`z=(Delta,Sx,Sy)` and produces four functions:

```text
(C1,C2,C3,C4) = NN_theta(Delta,Sx,Sy)
Y_hat = C1*gxy + C2*gxx + C3*Dx(gxy) + C4*Dy(gxx).
```

The hidden layers have 32 units each with tanh activations; the output is linear.
There are 1,316 trainable parameters. The response has no additive intercept.
The network is unconstrained in sign and function shape. It does not receive
`1/Delta`, energy powers, ratios, momentum coordinates, Hamiltonian IDs, the
geometric basis, source coefficients, or the old sparse predictor as inputs.

The four geometric structures remain supplied physical assumptions. The neural
experiment learns their coefficients, not arbitrary geometry. `Sx` means
`partial_x epsilon_V + partial_x epsilon_C`; a function of energies alone cannot
in general recover an energy derivative. This is why Sx and Sy are separate raw
inputs when asking the network to discover a dependence such as `Sx/Delta`.

## Independent labels and training

The existing matrix Kubo derivative produces pointwise complex labels. The
network fits their real part only after the imaginary-residual check passes;
reported errors include the full complex reference. Numerical centered
projector/metric differences supply all geometric features. Analytical geometry
is used exclusively to verify numerical quality.

H1–H4 supply 262,144 training rows; H5–H6 supply 131,072 validation rows. Their
previous runs retained only four witnesses per case and linear sufficient
statistics, so full nonlinear-training arrays were reconstructed once and
checked against those witnesses. These six Hamiltonians were already exposed.

Training uses TRAIN-only input means/standard deviations and geometry/target
RMS scales. The learned coefficient conversion back to original units is saved
in MODEL_FREEZE.json. One initialization (seed 20261016) received 4000 Adam
updates, then the prescribed L-BFGS phase. The validation score alone selected
the checkpoint. No formula or coefficient target entered either optimizer.

NN_H9 and NN_H10 were fixed before any data calculation and evaluated only after
the neural checkpoint and symbolic choices were frozen. These two new
Hamiltonians are now exposed; future tuning cannot call them fresh tests.

## Measured first-pilot result

Eight tests and 370 numerical checks passed. This is implementation/numerical
success, not attainment of the scientific accuracy or identification goal.

| Case | Role | Frozen neural relative L2 | Distilled response relative L2 |
|---|---|---:|---:|
| H5 | validation | 1.9710% | 0.3530% |
| H6 | validation | 1.1544% | 0.3116% |
| NN_H9 | new frozen test | 2.2317% | 0.3296% |
| NN_H10 | new frozen test | 1.7309% | 0.3338% |

The neural model failed the 1% per-Hamiltonian target. Its saved weights remain
the original frozen result; no post-test repair or extra training was performed.

## Reading a formula from the learned functions

A neural network does not print an exact equation. After freezing it, a separate
interpretation step searched zero and 45 single monomials
`c*Delta^p*Sx^a*Sy^b`, with `p=-2,...,2` and `a,b=0,1,2` for each channel.
Only the amplitude c was fitted to TRAIN neural outputs. Validation neural
outputs ranked these candidates; neither Kubo test labels nor source coefficients
were used to select them. This finite grammar is a stated post-hoc assumption.

| Channel | Highest-ranked candidate | Validation discrepancy from NN outputs | Adequate at <5%? |
|---|---|---:|---|
| C1 | `0.9423411544*Sx/Delta` | 38.89% | No |
| C2 | `-0.9902168083*Sy/Delta` | 11.90% | No |
| C3 | `-0.9980611663` | 2.03% | Yes |
| C4 | `-0.00003128769*Delta^2` | 86.22% | No |

The first two ranked structures match the expected inverse-gap dependence, but
they are not sufficiently faithful descriptions of the NN coefficients. The
fourth channel is a small spurious term; it was not silently rounded to zero.
The distilled response performs better on the two new tests, but this does not
retroactively make the neural model pass or prove recovery of each coefficient.

These observations illustrate the distinction between matching the sum Y and
identifying every C. One scalar label constrains a combination of four flexible
functions, and some contributions are weak or correlated. Low response error
alone cannot establish unique local coefficients. More optimization and better
experimental separation of coefficient contributions are distinct possible
follow-ups; neither has been executed here.

![Response errors](../workflow/outbox/Q1_2B_NN001/neural_response.png)

![Coefficient diagnostics](../workflow/outbox/Q1_2B_NN001/neural_coefficients.png)

## Code and saved-model usage

- `src/qgeom/q1_neural_model.py`: ordinary coefficient MLP and geometric head.
- `src/qgeom/q1_neural_data.py`: independent numerical data and QA.
- `src/qgeom/q1_neural.py`: bounded training, freeze and test protocol.
- `src/qgeom/q1_neural_post.py`: post-freeze symbolic interpretation and figures.
- `tests/test_q1_neural.py`: single shared experiment and implementation tests.
- `configs/Q1_2B_NN001.json`: complete fixed settings and new-test parameters.
- `workflow/outbox/Q1_2B_NN001/`: weights, scales, logs, metrics and provenance.

The following is a library usage example, not a request to regenerate data or
repeat the completed experiment. `raw` is an (n,3) float64 array of Delta/Sx/Sy;
`geometry` is an (n,4) array in the ordering specified above.

```python
import json
from pathlib import Path
from qgeom.q1_neural_model import load_weights, predict, original_coefficients

packet = Path('workflow/outbox/Q1_2B_NN001')
freeze = json.loads((packet/'MODEL_FREEZE.json').read_text(encoding='utf-8'))
network = load_weights(packet/'neural_weights.npz')  # numeric NPZ, no pickle
coefficients = original_coefficients(network, raw, freeze['scales'])
prediction = predict(network, raw, geometry, freeze['scales'])
```

The actually executed PowerShell commands were:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts\run_task.py --task Q1_2B_NN001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts\run_task.py --task Q1_2B_NN001 --phase science
```

The runner refuses duplicate successful evidence; do not reset its ledger.
Python 3.13.1, NumPy 2.2.2 and PyTorch 2.7.0 were already installed. No package
installation was performed. CPU only, two numerical threads, one worker.
The pilot used 21.035575400 s including its control probe; project consumption
is 119.132120700 of the retained 600 seconds. The result awaits review.
