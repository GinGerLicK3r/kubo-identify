# Third- and fifth-harmonic optical current

Task: `QGEOM_EFIELD35_PILOT_20261022`.

The fixed calibration passed **10 focused tests and 357 pilot checks**, including
48 direct finite-field Floquet solves. See the
[full report](../workflow/outbox/QGEOM_EFIELD35_PILOT_20261022/report.md).
The task calibrates independent microscopic labels.
It does not fit coefficients, train a model, select a geometric library, or
establish a learned quantum-geometric identity. Existing workflows and evidence
are preserved.

## Physical model and conventions

The benchmark consists of complete one-dimensional tight-binding models with
two internal components at the same lattice site. The specified coupling is
the uniform Peierls substitution

$$
H_A(k,t)=H(k+A(t)),\qquad j_A(k,t)=-\partial_kH(k+A(t)).
$$

There is no additional intra-cell dipole matrix. The fixed orbital convention
and this coupling define the model; the two components are not a truncation of
an unspecified material's bands. Units are electron charge magnitude,
$\hbar$, and lattice spacing equal to one. The lower band is filled at zero
temperature, the upper band is empty, and spin degeneracy is one. The response
is clean and adiabatically connected to the occupied-band projector, with no
phenomenological broadening or relaxation.

Use positive-frequency Fourier amplitudes:

$$
A(t)=a e^{-i\omega t}+a^*e^{i\omega t},\qquad E_+=i\omega a,
\qquad E(t)=-\partial_tA(t).
$$

The targets are the leading third and fifth harmonics of x current driven by
x electric field: $\sigma^{(3)}_{xxxx}(3\omega;\omega,\omega,\omega)$ and
$\sigma^{(5)}_{xxxxxx}(5\omega;\omega,\omega,\omega,\omega,\omega)$ in the
coefficient convention below. No extra permutation or factorial multiplier is
implicit. For a real cosine drive, $A_0=2|a|$ and $E_0=2|E_+|$. A Fourier
current coefficient $j_n$ corresponds to real harmonic peak amplitude
$2|j_n|$; normalizing by peak field instead of $E_+$ changes the reported
nonlinear coefficient.

## Highest-harmonic recursion

Let $H^{(r)}=\partial_k^rH(k)$ denote actual derivatives, and $\rho_n$ the
coefficient of $a^n e^{-in\omega t}$ in the density matrix. It is not an nth
derivative. With $\rho_0=P_{\mathrm{occ}}$ and
$\operatorname{ad}_{H_0}X=[H_0,X]$, the equation $i\dot\rho=[H_A,\rho]$ gives

$$
(n\omega-\operatorname{ad}_{H_0})\rho_n
=\sum_{r=1}^{n}\left[\frac{H^{(r)}}{r!},\rho_{n-r}\right].
$$

The coefficient of the current in powers of the positive-frequency vector
potential is

$$
J_n(k)=-\sum_{r=0}^{n}\frac{1}{r!}
\operatorname{Tr}\!\left[H^{(r+1)}\rho_{n-r}\right],
\qquad \sigma^{(n)}(k)=\frac{J_n(k)}{(i\omega)^n}.
$$

All $n+1$ current sectors are retained: the zero-field vertex and every
field-dependent contact vertex. There are four sectors for third harmonic and
six for fifth harmonic. Computing $\rho_5$ needs derivatives through order
five; its current also needs $H^{(6)}$. Omitting the latter is not a complete
fifth-harmonic Peierls calculation.

The primary route solves the orbital-matrix Liouvillian. An entrywise
eigenbasis check uses denominators $n\omega-E_a+E_b$. Diagonal entries have
denominator $n\omega$, so they must be retained. Every harmonic through order
five must lie strictly below the direct gap, and explicit denominator guards
reject near-resonant inverses. No $\eta$ is inserted to pass a failed guard.

Only positive harmonic sectors are needed for the leading term of each highest
harmonic. A factor of $a^*$ requires higher total field degree to reach the same
harmonic. Consequently this recursion needs no zero-frequency inverse. It does
not compute rectification, Kerr response, mixed-frequency susceptibilities, or
all contributions of fifth order to the fundamental. Individual $\rho_n$ need
not be Hermitian; negative-frequency coefficients supply their adjoints.

## Implementation and independent reference

| File | Role |
|---|---|
| [harmonic_current.py](../src/qgeom/observables/harmonic_current.py) | Orbital Liouvillian recursion, all current contacts, field conversion, trace/projector diagnostics, and entrywise spectral cross-check. |
| [harmonic_models.py](../src/qgeom/benchmarks/harmonic_models.py) | Explicit periodic two-component Hamiltonians and analytic Fourier derivatives through the required order. |
| [harmonic_floquet.py](../src/qgeom/validation/harmonic_floquet.py) | Directly sample $H(k+A(t))$ and $j(k+A(t))$, diagonalize the Sambe matrix, and extract current Fourier coefficients. |
| [test_harmonic_current.py](../tests/test_harmonic_current.py) | Ten executed mathematical, convention, and independent-reference controls. |

The entrywise route checks the same recursion and is not a second microscopic
definition. The finite-field reference instead samples the full Hamiltonian and
current without importing Hamiltonian jets, perturbative coefficients, geometry,
or learners. It identifies the Floquet state by its overlap with the zero-field
occupied state and reports tracking, eigen-residual, sideband-edge, time-norm
and current-reality diagnostics. It does not renormalize states separately at
each time to conceal truncation errors. Successful state assignment alone does
not demonstrate convergence.

For the real drive $A(t)=2a\cos\omega t$, the normalized finite-field harmonic
$j_n(a)/a^n$ approaches $J_n$ with leading corrections of order $a^2$. The fixed
amplitude and reference-resolution comparisons test that limit; finite-amplitude
agreement at a single amplitude is insufficient.

## Fixed pilot plan

| Item | Prescribed values |
|---|---|
| Models | F1 with inversion symmetry; F2 with broken inversion; F3 with higher Fourier hopping harmonics. |
| Frequencies | $\omega=0.22,\ 0.31$. |
| Pointwise anchors | $k=0.37,\ -0.83$. |
| Periodic BZ grids | $N=32,\ 64$. |
| Positive Fourier amplitudes for the reference | $a=0.06,\ 0.04,\ 0.02$. |
| Sambe cutoffs | 7 and 9. |
| Time samples | 128 and 192. |
| Primary output orders | Third and fifth harmonic; lower orders provide controls. |

In one dimension the integrated coefficient is

$$
\overline{\sigma}^{(n)}=\frac{1}{2\pi}
\int_{-\pi}^{\pi}\sigma^{(n)}(k)\,dk,
$$

approximated by the uniform periodic-grid mean, with no spin factor of two.
The gap/nonresonance condition, signal magnitude and grid dependence must be
reported before accepting integrated results.

Controls cover constant-Hamiltonian zero response; diagonal models with exact
contact contributions; orbital versus entrywise solves; trace preservation;
the coefficient identity $\sum_{r=0}^{n}\rho_r\rho_{n-r}=\rho_n$; constant
unitary covariance; energy-origin and electric-field conversion; derivative
checks; missing-derivative and resonance rejection; and a diagonal Bessel
reference for the sampled Floquet implementation. Inversion gives a BZ parity
control, and the full current must be compared with omission of its contact
sectors. All frozen gates passed; no repairs or threshold changes were used.

The largest relative discrepancies of the extrapolated pointwise coefficients
were 1.325622145786693e-6 for third harmonic and 3.7206935882166344e-6 for fifth
harmonic (the metric includes a 2e-7 absolute normalization floor). These compare
the leading perturbative coefficient with a quadratic extrapolation in a^2,
not with a single finite-amplitude response. Finite-amplitude contamination is
substantial for some fifth-harmonic cases; the saved amplitude curves retain it.

The worst 32-to-64-grid fifth-harmonic conductivity change is approximately
0.128%, in F3 at omega=0.22. Thus integrated accuracy has a weaker demonstrated
bound than the pointwise coefficient check. The two-grid test passed its frozen
tolerance; it does not certify asymptotic mesh convergence or arbitrary models.
Task execution used 6.312881000107154 seconds; cumulative use is
1143.0526202003075/1200 seconds. Prior evidence and budgets were preserved.

## Interpretation and future use

Pointwise coefficients are integrands in the declared orbital convention.
An arbitrary k-dependent orbital change requires appropriately transformed
position/current operators; ordinary derivatives alone do not establish that
covariance. This pilot does not cover disorder, thermal occupations, resonant
preparation, pulse spectra, arbitrary band truncations, or material predictions.
A small pointwise residual cannot certify BZ convergence or a nonzero signal.

After calibration, these microscopic labels could support a separately
authorized geometric-discovery study. That study would need candidate
projector-trace structures through the relevant derivative orders, rank and
conditioning checks, independently varied geometry at matched spectral data,
and frozen verification. The one-dimensional third/fifth-harmonic response is
not automatically represented by the existing Q1 or Ulrich libraries. No such
basis, coefficient function, sparse fit or neural model is learned in this task.

The method has established antecedents: [Passos et al. (2018), *Nonlinear optical
responses of crystalline systems: Results from a velocity gauge
analysis*](https://arxiv.org/abs/1712.04924) develops finite-band velocity-gauge
response calculations, and [Ventura et al. (2017), *Gauge covariances and nonlinear
optical responses*](https://arxiv.org/abs/1703.07796) discusses density-matrix
response, gauge covariance and band-truncation issues. These are methodological
references, not evidence of novelty. The saved numerical checks validate only
the explicitly specified pilot cases and tolerances.
