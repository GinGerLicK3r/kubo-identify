# Return — Q1_2B_ID001, version 1.0

Status: **READY_FOR_REVIEW**. Local test completion does not grant scientific acceptance
or authorize another experiment. The report identifies the actual new task;
the earlier sparse, NN001, and NN002 returns remain unchanged.

## Result

Both fixed designs have rank four at every N256 momentum point. The median
column-scaled geometric condition number falls from
**772.8060396009632** for narrow parameter variations
to **4.660648732229419** for diverse textures, a ratio
of medians **165.81512231480528**. Maximum values are
11942.042905111644 and 91.96435910408326.
All identification points meet the fixed rank and condition limits; no point
was excluded. The control diagnoses conditioning only: no control Kubo labels
were calculated, so this is not a measured control-versus-treatment coefficient
accuracy comparison and is not a neural architecture comparison.

Frozen coefficient recovery, compared with source values only after freezing:

| Coefficient | Relative L2 error | Absolute RMS error | N256/N128 matched-point error ratio | Goal |
|---|---:|---:|---:|---|
| C1 | 0.23151% | 0.000135286913 | 0.249989 | PASS |
| C2 | 0.12363% | 6.40007358e-05 | 0.249892 | PASS |
| C3 | 0.06247% | 0.000624705078 | 0.249902 | PASS |
| C4 | undefined (zero reference) | 0.000207477936 | 0.249537 | PASS |

C1/C2/C3 reference functions are Sx/Delta, -Sy/Delta, and -1; C4's reference is
zero. The reported relative errors aggregate all six spectral profiles and
all momentum points, including zero-reference profiles in the error numerator.
These source functions never enter the reconstruction. The fourfold error
reduction on refinement supports second-order FD discretization as the
dominant remaining error here. There is no symbolic-regression result.

Fresh geometry-transfer result (four geometry families, six spectra each,
24 complete N256 grids): `{"equal_case_response_R": 0.0006527109948877463, "maximum_case_response_R": 0.0010409657198212788, "all_response_goals_met": true, "independent_geometry_families": 4, "spectral_cases": 6, "evaluations": 24, "full_grid_points_per_case": 65536}`.
Source diagnostics: `{"maximum_analytic_relative": 7.781864378862818e-16, "equal_case_FD_relative": 0.0007746652996694471}`.
Using exact coefficients with FD geometry has a different error from using
recovered coefficients: the latter can partly absorb discretization bias.
Every fresh case and all coefficient goals pass in this run. Goals remain 1%
relative response, 5% nonzero coefficient relative error, and .01 zero-channel
absolute RMS. Scientific findings are distinct from software pass status.

## Construction and independence

H(k)=d0(k) I+r(k) n(k).sigma, r>0. Numerical eigenvectors of n.sigma are reused
under scalar shifts and positive r(k), with the eigenvalue equation checked
for every actual H. Eigenvalues are d0 +/- r; Delta=2r and Si=2 partial_i d0
are cross-checked against matrix-derived spectral inputs. All profiles keep
the valence band below mu=0 and conduction band above it, and pass the gap rule.
The Brillouin zone, e=hbar=a=1, occupation and local routing conventions are
the same as the established reduced static interband paramagnetic q1 target.
This is not a calculation of the complete conductivity.

The immutable config contains eight new identification textures I01-I08,
eight narrow controls C01-C08, four new tests I09-I12, and six shared spectra.
Texture parameters were generated deterministically using a fixed stdlib RNG
seed before outcomes. Narrow controls perturb I01 by at most .005 in prescribed
parameters. No adaptive texture search or outcome-based selection occurred.
All eight identification textures enter each local solve. A single column RMS
normalization from identification geometry is also used for control comparison.

At each of 65,536 points, the eight numerical Kubo labels and 8-by-4 projector-FD
geometry matrix determine four unknown coefficients by unregularized SVD least
squares. Numerical geometry uses centered periodic projector differences;
analytical geometry is only a quality diagnostic. Kubo labels use exact matrix
current/second-derivative jets and numerical eigenvectors through the unchanged
independent q1 kernel. No inverse-gap feature or analytical coefficient teacher
is supplied to this solve. Source expressions are introduced only in post.py
after coefficient freezing and fresh transfer. There is no neural training.

All eight identification geometries have N128/N256 refinement, and I09 has
an additional prescribed N128 check. Coarse recovery reuses fine-grid Kubo
labels at exactly the coincident coarse points; only FD geometry changes.
These are pointwise quantities, with no quadrature or changed momentum target.
The existing NN001/NN002 results were reviewed, not recomputed. None contained
these independently specified angular textures at matching spectra. All older
source/config/outbox hashes and the ledger byte prefix remain unchanged.

## Scope of the conclusion

The output is a numerical coefficient table at sampled spectral points, not a
trained global function, a discovered exact equation, or proof for every
two-band Hamiltonian. Fresh tests change geometry while deliberately retaining
the identification spectra/momenta; no spectral extrapolation is tested.
All textures have global smooth angular coordinates and are topologically
trivial. Full rank is a finite-grid result in this fixed four-element geometric
basis. Total-derivative conventions remain fixed. Comparisons with the earlier
NN002 errors are not controlled method comparisons because the data differ.

## Tests, numerical checks, and provenance

Runner status: `PASSED`. Unittest methods: 8.
Numerical checks: 1040 PASS,
0 required failures. No numerical run was repeated.
Stop reason: `None`. Saved test output is returned verbatim.

Checks include matrix derivatives versus finite differences; periodic H;
finite-q ordered Kubo amplitudes versus the derivative implementation;
eigenpairs; isospectral raw inputs; gaps and band occupations; complex residuals;
projector geometry versus analytical diagnostics; N128/N256 convergence; random
band-phase invariance; full-grid rank and conditioning; normal-equation
stationarity; frozen-file hashes and event chronology; all saved predictions;
and unchanged historical evidence. The finite-q relative errors are
`[1.3779351700949528e-07, 3.444879813776479e-08]` for q=.001 and .0005.
There are 29 main grid eigensolves and
5 small independent finite-q eigensolves,
72 full-grid Kubo case evaluations and
5 additional direct diagnostic evaluations.

Versions: `{"python": "3.13.1", "numpy": "2.2.2", "matplotlib": "3.10.1"}`. Config SHA-256:
`34ed8f3105ca5d2da20bd6b3a68445b4143b53dff9b118c4052728d70f1341f6`. Ticket SHA-256: `57105d0a60a347f73f0367f92fc0e64a9f1ee72ff547848fa9ec4840219f25b8`.
The exact executed source, its hash manifest, before/after state and ledger,
configuration, split manifest, command environments, and events are returned.
`sample_data.npz` contains 1024 fixed points from every case, with exact indices,
raw inputs, identification/control geometry, identification labels, recovered
coefficients, fresh geometry, labels, and predictions. `cache_manifest.json`
gives paths, shapes, dtypes, sizes and hashes for all full local arrays.
Full arrays remain local to keep the review ZIP small. Plots were generated
with the already installed Matplotlib and visually inspected.

## Actually executed commands and resources

From the canonical repository in PowerShell:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/prepare_q1_identifiability.py
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_ID001 --phase controls
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_task.py --task Q1_2B_ID001 --phase science
```

These are actual historical reproduction commands; guards prevent replay over
completed/exposed evidence in this working checkout. The science subprocess
executes `python -B -m unittest discover -s tests -p test_q1_identifiability.py -v`.
Do not bypass accounting or those guards. `scripts/package_q1_identifiability.py`
packages saved results without importing numerical libraries.

Task use **33.587275700/180 seconds**. Previous cumulative use
306.025137500; new cumulative use
**339.612413200/600 seconds**, leaving **260.387586800 seconds**.
Two numerical threads and one worker; enforced timeout control passed.
Peak working set 763846656 bytes is measured, not a
claimed hard memory limit. AI interaction usage is unavailable; editing and
stdlib packaging time are separate from numerical subprocess accounting.

## Review checkpoint

Established locally: diverse matched-spectrum geometries substantially improve
conditioning, allow stable coefficient recovery, and transfer to four new
geometry families in the tested domain. Main remaining issue: learning a global
coefficient function and testing independent spectral inputs. A later bounded
proposal could use these Kubo-derived coefficient tables as supervision for a
shared spline/network with independent spectral and geometry holdouts. That
training is not part of this task and has not been started. I09-I12 are now
exposed, and all older final-test exposure records remain in force.
