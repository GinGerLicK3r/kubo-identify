# Flat-band third- and fifth-harmonic geometric discovery

Task: `QGEOM_FLAT_E5_DISCOVERY_20261023`. **The frozen pilot passed: five focused
tests and 118 checks.** The result is a candidate compact geometric identity,
awaiting analytical and literature review. The preceding
[optical-current calibration](source/docs/HIGH_ORDER_OPTICAL_CURRENT.md) supplies the
microscopic response implementation, not a learned geometric answer.

The question is whether integrated longitudinal third- and fifth-harmonic
currents of flat two-band models admit a compact representation in projector
derivatives, and which structures are needed beyond powers of the metric.
This is construction-informed finite-dictionary regression. Neither the
geometric dictionary nor the spectral pole structure is learned from scratch.

## Recovered candidate and what the extra terms accomplish

With the definitions below, the fitted and rationalized formulas are

$$
Y_3=\frac{12ir}{D_3(r)}\left[5\langle g^2\rangle-(1+r^2)\langle Q\rangle\right],
$$

$$
\begin{aligned}
Y_5={}&-\frac{30ir}{D_5(r)}\big[42\langle g^3\rangle
-14(1+5r^2)\langle gQ\rangle\\
&\qquad-14(1+14r^2)\langle(g')^2\rangle
+(1+15r^2+8r^4)\langle R\rangle\big]
-\frac{252r^4}{D_5(r)}\langle\chi\rangle .
\end{aligned}
$$

Here $Y_n=\Delta^{n-1}\overline\sigma^{(n)}$. In particular, these are
**BZ-integrated** formulas; they are not asserted to hold pointwise before
total derivatives have been integrated out.

The nonzero $(g')^2$ and $\chi$ terms go beyond the previously inspected
constant-speed helix. They are learned from response labels for varying
textures, rather than copied from that analytical limit. The chirality term
is real in the chosen Fourier convention and reverses under $H\mapsto H^*$.
This fifth-harmonic component is not a claim of dissipative DC conductivity.

| Frozen comparison | Relative held-out error |
|---|---:|
| E3, metric-square-only fit | 1.02949 |
| E3, full imaginary-sector formula | $1.18\times10^{-13}$ |
| E5 imaginary sector, fit omitting $(g')^2$ | 0.848553 |
| E5, full imaginary-sector formula | $2.34\times10^{-13}$ |
| E5 chirality-sector residual / full complex response norm | $7.42\times10^{-14}$ |

The worst individual imaginary-sector E5 prediction error is
$2.84\times10^{-12}$. The real chirality signal has 0.3393% of the full
held-out complex-response norm, so that small sector was not tested by an
absolute-zero-only comparison. Its inclusion matters even though the larger
error in the restricted even dictionary comes from omitting $(g')^2$.

These very small errors measure agreement with the independent perturbative
labels. The genuinely different finite-field Floquet method agrees after
fixed amplitude extrapolation to $4.96\times10^{-6}$ at worst for E5;
cutoff/time-grid refinement changes it by at most $1.49\times10^{-6}$.
The gated BZ 64-to-128 change is $7.10\times10^{-14}$ for the E5 imaginary
sector in these smooth models. The real-sector arrays and geometric chirality
are saved on both grids, but there was no separate real-sector grid gate.
Do not interpret perturbative fit precision as experimentally meaningful
accuracy or as a universal error bound.

All training designs have full column rank; the largest scaled condition
number is $8.27\times10^4$ (E5 even sector). Fixed rationalization changed its
coefficients by at most $1.35\times10^{-5}$, passed validation, and was frozen
before the held-out labels were evaluated. No test set retuning, numerical
repair, failed gate, LASSO search or neural training occurred. This is
physics-informed coefficient regression with a prescribed invariant and pole
basis. It demonstrates transfer across the frozen textures, frequencies and
gap scaling, while an analytical proof and broader novelty check remain open.

![Held-out response and frozen geometric predictions](evidence/pilot-01/heldout_prediction.png)

## Model, coupling and target

Use complete one-dimensional two-component models in a fixed orbital basis,
with co-located components and no additional intra-cell dipole matrix:

$$
H(k)=\frac{\Delta}{2}\,\mathbf n(k)\cdot\boldsymbol\sigma,
\qquad
\mathbf n=(\sin\theta\cos\phi,\sin\theta\sin\phi,\cos\theta),
\qquad \Delta>0.
$$

The lower band is filled at zero temperature and the upper band empty. The
response is clean, with no phenomenological broadening. Set electron charge
magnitude, $\hbar$, lattice spacing and spin degeneracy to one. The coupling
and current are $H_A(k,t)=H(k+A(t))$ and $j_A=-\partial_kH(k+A(t))$.
For $A(t)=a e^{-i\omega t}+a^*e^{i\omega t}$, use $E_+=i\omega a$ and the
leading coefficient $j_n=\sigma^{(n)}E_+^n$ at frequency $n\omega$.
No extra factorial or permutation multiplier is implicit. All harmonics
through fifth order lie below the direct gap.

The target is the BZ mean

$$
\overline\sigma^{(n)}=\frac{1}{2\pi}\int_{-\pi}^{\pi}
\sigma^{(n)}(k)\,dk,\qquad n=3,5.
$$

The fixed families use $\theta(k)=\theta_0$ plus sine/cosine harmonics 1--3,
and $\phi(k)=\phi_0+mk$ plus sine/cosine harmonics 1--3, with integer winding
$m$. These give periodic textures with varying speed and shape on the Bloch
sphere. Finite Fourier content of the angles does not imply finite hopping
range of the Hamiltonian. The split has eight training, two validation and
two held-out test textures. Training and validation use uniform periodic
$N=64$ grids; test textures use both $N=64$ and $128$. Exact coefficients,
gaps, frequency ratios and control settings belong to the task configuration.

## Microscopic labels and geometric inputs

The primary labels come from the calibrated orbital Liouvillian recursion,
including all Hamiltonian and current contacts through $H^{(6)}$ for fifth
harmonic. They do not use the candidate geometric formula or fitted
coefficients. The eigenbasis implementation checks the same recurrence; it
is not an independent response definition.

The independent reference samples the full $H(k+A(t))$ and current directly,
constructs a finite-field Sambe problem and extrapolates normalized harmonics
in $a^2$. Its direct trigonometric callbacks do not import the Taylor jets,
response recursion or regression. These fixed pointwise reference checks
audit the microscopic labels; they do not independently validate every BZ
integration or every fitted coefficient.

Hamiltonian derivatives are constructed by Taylor-series arithmetic.
Occupied-band projector derivatives are obtained separately with the existing
spectral projector-jet recursion. Geometry uses derivatives through order
three, without finite differences of arbitrarily phased eigenvectors. Define
actual derivatives $P^{(r)}=\partial_k^rP$ and

$$
g=\tfrac12\operatorname{Tr}(P'P'),\quad
Q=\tfrac12\operatorname{Tr}(P''P''),\quad
R=\tfrac12\operatorname{Tr}(P'''P'''),\quad
g'=\operatorname{Tr}(P'P''),\quad
\chi=\operatorname{Im}\operatorname{Tr}(P'P''P''').
$$

Here $Q$ and $R$ are names for these derivative norms, not established
response coefficients. Write $\langle f\rangle=(2\pi)^{-1}\int f(k)\,dk$.
The third-order dictionary is $[\langle g^2\rangle,\langle Q\rangle]$.
The fifth-order reflection-even dictionary is
$[\langle g^3\rangle,\langle gQ\rangle,\langle(g')^2\rangle,\langle R\rangle]$;
the reflection-odd sector additionally contains $\langle\chi\rangle$.
These are candidate spanning sets, not a proved complete or minimal basis.

Complex conjugation $H\mapsto H^*$ reverses $\chi$ and preserves the four
even structures. For odd order, the microscopic convention implies
$\overline\sigma^{(n)}[H^*]=-\overline\sigma^{(n)}[H]^*$.
Thus a real fifth-order sector is not excluded by this symmetry. In
particular, $\chi$ is not generally a periodic total derivative; constant-speed
helices are insufficient to audit its contribution. Imaginary and real
sectors must both be checked.

## Frozen regression and verification

Let $r=\omega/\Delta$ and $D_n(r)=\prod_{j=1}^{n}(1-j^2r^2)$.
The dimensionless target is $Y_n=\Delta^{n-1}\overline\sigma^{(n)}$.
The supplied rational dictionaries are

$$
Y_3^{\rm cand}=i\sum_{F\in\{g^2,Q\}}\langle F\rangle
\frac{c_{F,1}r+c_{F,3}r^3}{D_3(r)},
$$

$$
Y_5^{\rm cand}=i\sum_{F\in\{g^3,gQ,(g')^2,R\}}\langle F\rangle
\frac{c_{F,1}r+c_{F,3}r^3+c_{F,5}r^5}{D_5(r)}
+\langle\chi\rangle\frac{d_0+d_2r^2+d_4r^4}{D_5(r)}.
$$

All fitted coefficients are real. The $d_0$ column deliberately includes a
static-limit distractor; it is not evidence of a nonzero static current.
The pole locations and numerator powers are physical priors. Recovering
coefficients within this library is narrower than unrestricted symbolic
discovery. Common denominators may contain factors that cancel in the result.

Ordinary least squares fits training rows only, with column scaling and
rank/conditioning diagnostics. A deterministic rationalization with denominator
at most 16 is accepted only if the largest absolute coefficient change is
strictly below $10^{-3}$ **and** its validation response error is at most
$10^{-6}$. Otherwise the raw fitted coefficients remain the candidate.
Validation therefore participates in this fixed representation choice.
Coefficients and this choice are frozen before computing held-out responses.
The real fifth-order residual is normalized against the full complex response
to handle a possibly small odd sector; its signal fraction is reported too.

The fixed restricted comparisons retain only $g^2$ at third order and omit
$(g')^2$ from the even fifth-order dictionary. They test the usefulness of
these specific additional columns, not uniqueness of the full representation.
Held-out checks include new prescribed textures/frequency ratios, the 64-to-128
grid comparison, gap scaling, complex-conjugation covariance and the direct
finite-field reference. At the smallest prescribed amplitude, the latter
compares Sambe cutoff/time-sample settings $9/192$ and $11/256$ as a fixed
resolution check. Preserve failed checks and actual errors; do not
retune the dictionary or thresholds after inspecting test responses.

Before fitting, the simple constant-polar-angle helix limit was inspected
analytically and recognized as related to isolated two-level dimers. That
exposure is part of the information regime: the study is not blind to every
solvable limit. General periodic textures are needed to avoid relying on
special identities of that limit.

## Prior work and claim limits

[Passos et al. (2018)](https://arxiv.org/pdf/1712.04924), Eqs. (31)--(32),
already give arbitrary-order finite-band velocity-gauge response, and
[Ventura et al. (2017)](https://arxiv.org/pdf/1703.07796) give the
covariant-derivative density-matrix framework. The proposed system is covered
by those general theories. A compact reduction of their fifth-order result
to integrated geometric invariants would be a specialization, not a new
general response formalism.

[Avdoshkin and Popov](https://arxiv.org/html/2205.15353v1) establish geometric
information beyond the metric and Berry curvature, including flat-band
examples and finite-wavevector linear response.
[Mitscherling, Avdoshkin and Moore](https://arxiv.org/html/2412.03637v2)
develop higher projector invariants and explicit second-order optical
applications. Nonlinear response of two-level systems with permanent dipoles
is also established, for example by
[Bavli, Heller and Band (1990)](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.41.3960).
The bounded literature check did not locate this exact compact fifth-harmonic
reduction; it does not establish priority.

Any successful fit is a numerically supported candidate identity on the frozen
cases. Analytical reduction, integration-by-parts identities and a completeness
argument remain necessary for a general theorem. The scope is one-dimensional,
flat, filled, clean two-band Peierls models in the stated orbital convention.
It does not establish dispersive-band, multiband, resonant, finite-temperature
or material response, nor equivalence under arbitrary momentum-dependent
orbital transformations with untransformed position/current operators.

Implementation: [texture and geometry inputs](source/src/qgeom/benchmarks/flat_optical_geometry.py),
[discovery driver](source/scripts/run_flat_optical.py), and
[focused checks](source/tests/test_flat_optical.py). Scientific execution and budget
accounting belong to the task's accounted runner. The original prospective
setup is retained verbatim in the packet's source_frozen evidence. This
document adds the measured result without changing that plan.


## Executed pilot: QGEOM_FLAT_E5_DISCOVERY_20261023

Status: **CANDIDATE_FORMULA_PASS_READY_FOR_REVIEW**. Focused tests: {"tests": 5, "failures": 0, "errors": 0, "passed": true}.

Fit and held-out diagnostics:

```json
{
  "3": {
    "full": {
      "rank": 4,
      "columns": 4,
      "condition": 200.5084271011967,
      "singular_values": [
        9.702645170988301,
        1.3148479231490144,
        0.3570854412190512,
        0.048390211380449216
      ]
    },
    "coefficients_raw": [
      [
        60.00000000000195,
        -8.348874301028556e-11
      ],
      [
        -11.999999999999513,
        -12.000000000014964
      ]
    ],
    "coefficients_frozen": [
      [
        60.0,
        0.0
      ],
      [
        -12.0,
        -12.0
      ]
    ],
    "rationalized": true,
    "rational_distance": 8.348874301028556e-11,
    "train_relative": 3.2138487513399395e-13,
    "validation_relative": 1.604862674832148e-14,
    "ablation_train_relative": 0.997026829402288,
    "ablation_validation_relative": 1.0008273996606476,
    "ablation_coefficients": [
      1.203176828035276,
      -58.79682317212453,
      0.0,
      0.0
    ],
    "ablation_diagnostics": {
      "rank": 2,
      "columns": 2,
      "condition": 7.379290791098347,
      "singular_values": [
        6.865450943908685,
        0.930367312830454
      ]
    },
    "test_relative": 1.2025156410049746e-13,
    "test_refined_relative": 1.1809122643798522e-13,
    "test_worst_case_relative": 3.0894369158991815e-13,
    "ablation_test_relative": 1.0294947088537398,
    "grid_relative": 1.0624990413430072e-14
  },
  "5": {
    "full": {
      "rank": 12,
      "columns": 12,
      "condition": 82703.85609012767,
      "singular_values": [
        16.620879368330325,
        3.016246525653881,
        1.5590464633707581,
        0.35398879592288757,
        0.28292537201341933,
        0.10045037569183873,
        0.03325298760341801,
        0.033204318984952096,
        0.018229065380165475,
        0.003119146199833606,
        0.0021393758268235512,
        0.00020096861445272266
      ]
    },
    "coefficients_raw": [
      [
        -1259.9999999968963,
        -2.722825532632113e-07,
        5.98641137433137e-06
      ],
      [
        419.9999999987677,
        2100.00000011217,
        -2.528877202886971e-06
      ],
      [
        419.9999999938514,
        5880.000000583494,
        -1.34485568542317e-05
      ],
      [
        -29.999999999874653,
        -450.00000001177705,
        -239.99999972898038
      ]
    ],
    "coefficients_frozen": [
      [
        -1260.0,
        0.0,
        0.0
      ],
      [
        420.0,
        2100.0,
        0.0
      ],
      [
        420.0,
        5880.0,
        0.0
      ],
      [
        -30.0,
        -450.0,
        -240.0
      ]
    ],
    "rationalized": true,
    "rational_distance": 1.34485568542317e-05,
    "train_relative": 1.1698488970227134e-13,
    "validation_relative": 1.1823682025304207e-13,
    "ablation_train_relative": 0.054453531132768344,
    "ablation_validation_relative": 0.19778772598875247,
    "ablation_coefficients": [
      -1004.9000331540309,
      3571.399535967555,
      -2.9378429357886534e-06,
      331.0692789374612,
      854.9699050977105,
      6.453642848513644e-07,
      0.0,
      0.0,
      0.0,
      -22.119384502392062,
      -339.67138303291927,
      -240.0000000159888
    ],
    "ablation_diagnostics": {
      "rank": 9,
      "columns": 9,
      "condition": 38305.13498212874,
      "singular_values": [
        14.626789986402919,
        1.3719999221111652,
        0.4017009337435765,
        0.08839884561699905,
        0.06318215880672186,
        0.03767974041607924,
        0.005926516825784841,
        0.002427730134856173,
        0.00038184932629077144
      ]
    },
    "test_relative": 1.750570304599816e-13,
    "test_refined_relative": 2.3390752856370587e-13,
    "test_worst_case_relative": 2.842041102750625e-12,
    "ablation_test_relative": 0.8485528131707613,
    "grid_relative": 7.101120862456247e-14
  },
  "chirality": {
    "coefficients_raw": [
      4.5246738746007385e-11,
      -5.265395520043384e-09,
      -251.99999986556907
    ],
    "coefficients_frozen": [
      0.0,
      0.0,
      -252.0
    ],
    "rationalized": true,
    "diagnostics": {
      "rank": 3,
      "columns": 3,
      "condition": 116.52306672852997,
      "singular_values": [
        8.42170202248567,
        1.0342685203043784,
        0.07227497746953537
      ]
    },
    "train_relative": 6.866667488420258e-14,
    "validation_relative": 3.431908898937282e-14,
    "validation_real_fraction": 0.00033431428590632574,
    "test_relative": 7.421160894224031e-14,
    "test_real_fraction": 0.0033931486436305103
  }
}
```

Failed checks (retained without threshold changes):

```json
[]
```

The model manifest, raw complex responses, numerical projector geometry,
pre-heldout coefficient freeze, finite-field Floquet records, all checks and
logs are under evidence/. Actual source and source hashes are included.
Held-out H1/H2 and their frequencies are now exposed; do not call them fresh again.

## Reproduction and accounting

These parent commands were actually executed from the canonical repository:

```powershell
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_framework_checks.py --task QGEOM_FLAT_E5_DISCOVERY_20261023 --timeout 10 tests-01 scripts/check_flat_optical.py
& 'C:\Users\goose\AppData\Local\Programs\Python\Python313\python.exe' -B scripts/run_framework_checks.py --task QGEOM_FLAT_E5_DISCOVERY_20261023 --timeout 25 pilot-01 scripts/run_flat_optical.py
```

Every child command and attempt is recorded in executed_commands.json and
command.json/test_output.txt/result.json. Failed attempts, if any, remain
in the packet. The closed-task guard prevents accidental repeat computation.

New scientific/test time: 4.662213900 seconds. Project cumulative:
1147.714834100/1200 seconds;
remaining 52.285165900 seconds. No budget reset.
All prior source and task states and the prior ledger prefix were preserved.

This finite pilot supports or rejects the frozen candidate span within this
model class; it is not an analytic universal proof or a priority certification.
Stop for review. No new task, expanded calculation, or GitHub push followed.
