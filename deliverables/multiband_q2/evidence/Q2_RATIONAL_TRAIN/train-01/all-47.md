# The 47-term multiband $q^2$ correction

For an ordered pair of nondegenerate bands $(\nu,\gamma)$ at one momentum, the table gives the correction $Y^{\nu\gamma}_{ij,hk}$ to the static interband conductivity summand when the midpoint vertex is replaced by the line-integrated current vertex. The quadratic term in the pair summand is $\sum_{h,k}Y^{\nu\gamma}_{ij,hk}q_hq_k$, with $e=\hbar=1$. Band occupations, integration over the Brillouin zone, and the sum over external pairs are subsequent steps.

## Reading the formula

Each block $b$ supplies one energy weight $W_b$ and a sum of geometric terms $G_b=\sum_r c_{br}G_{br}$. For any expression $F$, define

$$
\mathcal P F_{ij,hk}=F_{ij,hk}-F_{ji,hk}+F_{ij,kh}-F_{ji,kh}.
$$

Then the full correction is

$$
Y^{\nu\gamma}_{ij,hk}=\sum_{b=1}^{12}\frac{1}{s_b}\sum_{\text{external spectator of }b}\mathcal P\!\left[W_b G_b\right]_{ij,hk}.
$$

The outer spectator sum runs over $\mu\notin\{\nu,\gamma\}$ in blocks 2, 5, and 6. In all other blocks evaluate the expression once. Sums over $\sigma,\tau$ are written inside the table. All summed bands are distinct from the indicated fixed bands and from one another. The four permutations act on the energy and geometry together. The divisor $s_b$ counts permutations preserving the energy factor, so each distinct placement has the catalog normalization.

Write $D=\varepsilon^\gamma-\varepsilon^\nu$, $D_\mu=\varepsilon^\mu-\varepsilon^\nu$, $v^a_d=\partial_d\varepsilon^a$, and $H^a_{de}=\partial_d\partial_e\varepsilon^a$. All displayed weights already include the common $D^{-2}$ Kubo denominator. $g$ is the quantum metric, $\Omega$ the Berry curvature, $T$ the symmetric skewness tensor and $\mathcal T$ the torsion. One band superscript denotes the single-band object and two superscripts specify the band pair. Inside each closed loop, $e^{ab}_i=\mathrm{i}P^a(\partial_i P^b)P^b$. A derivative inside a trace acts on the following factor, while a derivative preceding a trace acts on the whole loop.

For example, block 10 has a single term. Its four permutations and $s_{10}=4$ give $-H^\gamma_{hk}\Omega^{\nu\gamma}_{ij}/(12D)$, using the symmetry of the Hessian and antisymmetry of the curvature.

## Fitted terms

The column ID is zero-based in the common 655-column catalog. Each coefficient below is the rationalized least-squares refit after the raw-energy search.

### Block 1 · $W_{1}=1$ · $s_{1}=4$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 10 | $-1/24$ | $\partial_h\partial_k\Omega^{\nu\gamma}_{ij}$ |
| 16 | $-1/12$ | $g^{\nu}_{hi}\,\Omega^{\nu\gamma}_{jk}$ |
| 17 | $-1/12$ | $g^{\nu}_{hk}\,\Omega^{\nu\gamma}_{ij}$ |
| 21 | $-1/12$ | $\Omega^{\nu}_{hi}\,g^{\nu\gamma}_{jk}$ |
| 26 | $-1/4$ | $g^{\gamma}_{hi}\,\Omega^{\nu\gamma}_{jk}$ |
| 28 | $1/12$ | $\Omega^{\gamma}_{hi}\,g^{\nu\gamma}_{jk}$ |
| 40 | $1/6$ | $\operatorname{Im}\big[\operatorname{tr}\!\big(\partial_h\,e^{\gamma\nu}_i\,\partial_k\,e^{\nu\gamma}_j\big)\big]$ |
| 53 | $1/6$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\partial_h\,\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\sigma}_j\,e^{\sigma\nu}_k\big)\big]$ |
| 57 | $-1/6$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\partial_i\,\operatorname{tr}\!\big(e^{\nu\gamma}_j\,e^{\gamma\sigma}_h\,e^{\sigma\nu}_k\big)\big]$ |
| 71 | $-1/6$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\sigma}_h\,\partial_j\,e^{\sigma\nu}_k\big)\big]$ |
| 79 | $1/6$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\sigma}_h\,e^{\sigma\gamma}_i\,\partial_k\,e^{\gamma\nu}_j\big)\big]$ |
| 81 | $1/6$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\sigma}_h\,e^{\sigma\gamma}_k\,\partial_i\,e^{\gamma\nu}_j\big)\big]$ |
| 116 | $-1/6$ | $\sum_{\sigma,\tau\notin\{\nu,\gamma\}}\operatorname{Im}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\sigma}_h\,e^{\sigma\tau}_j\,e^{\tau\nu}_k\big)\big]$ |

### Block 2 · $W_{2}=D_\mu/D$ · $s_{2}=4$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 216 | $-1/12$ | $g^{\nu\gamma}_{hi}\,\Omega^{\nu\mu}_{jk}$ |
| 219 | $-1/12$ | $g^{\nu\gamma}_{hi}\,\Omega^{\gamma\mu}_{jk}$ |
| 221 | $1/4$ | $\Omega^{\nu\gamma}_{hi}\,g^{\nu\mu}_{jk}$ |
| 224 | $-1/4$ | $\Omega^{\nu\gamma}_{hi}\,g^{\gamma\mu}_{jk}$ |
| 253 | $-1/3$ | $\operatorname{Re}\big[\partial_h\,\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_j\,e^{\mu\nu}_k\big)\big]$ |
| 255 | $-1/6$ | $\operatorname{Re}\big[\partial_h\,\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_k\,e^{\mu\nu}_j\big)\big]$ |
| 282 | $-1/6$ | $\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_h\,\partial_k\,e^{\mu\nu}_j\big)\big]$ |
| 284 | $1/6$ | $\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_j\,\partial_h\,e^{\mu\nu}_k\big)\big]$ |
| 288 | $-1/3$ | $\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\mu}_h\,e^{\mu\gamma}_i\,\partial_k\,e^{\gamma\nu}_j\big)\big]$ |
| 294 | $-1/6$ | $\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\mu}_i\,e^{\mu\gamma}_h\,\partial_k\,e^{\gamma\nu}_j\big)\big]$ |
| 400 | $1/3$ | $\sum_{\sigma\notin\{\nu,\gamma,\mu\}}\operatorname{Im}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_h\,e^{\mu\sigma}_j\,e^{\sigma\nu}_k\big)\big]$ |
| 402 | $1/6$ | $\sum_{\sigma\notin\{\nu,\gamma,\mu\}}\operatorname{Im}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_j\,e^{\mu\sigma}_h\,e^{\sigma\nu}_k\big)\big]$ |
| 406 | $-1/3$ | $\sum_{\sigma\notin\{\nu,\gamma,\mu\}}\operatorname{Im}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\sigma}_h\,e^{\sigma\mu}_j\,e^{\mu\nu}_k\big)\big]$ |
| 408 | $-1/6$ | $\sum_{\sigma\notin\{\nu,\gamma,\mu\}}\operatorname{Im}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\sigma}_h\,e^{\sigma\mu}_k\,e^{\mu\nu}_j\big)\big]$ |

### Block 3 · $W_{3}=v^\gamma_h/D$ · $s_{3}=2$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 457 | $-1/24$ | $\partial_k\Omega^{\nu\gamma}_{ij}$ |
| 467 | $1/6$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\sigma}_j\,e^{\sigma\nu}_k\big)\big]$ |

### Block 4 · $W_{4}=v^\gamma_i/D$ · $s_{4}=2$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 479 | $1/36$ | $\partial_h\Omega^{\nu\gamma}_{jk}$ |
| 480 | $-1/12$ | $T^{\nu\gamma}_{hjk}$ |
| 482 | $1/36$ | $\operatorname{Im}\big[\mathcal{T}^{\nu\gamma}_{h,jk}\big]$ |
| 491 | $-1/12$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_j\,e^{\gamma\sigma}_h\,e^{\sigma\nu}_k\big)\big]$ |

### Block 5 · $W_{5}=v^\mu_h/D$ · $s_{5}=2$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 517 | $-1/6$ | $\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_j\,e^{\mu\nu}_k\big)\big]$ |
| 519 | $-1/6$ | $\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\mu}_k\,e^{\mu\nu}_j\big)\big]$ |

### Block 6 · $W_{6}=v^\mu_i/D$ · $s_{6}=2$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 572 | $1/6$ | $\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_j\,e^{\gamma\mu}_h\,e^{\mu\nu}_k\big)\big]$ |

### Block 7 · $W_{7}=v^\nu_h/D$ · $s_{7}=2$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 601 | $1/24$ | $\partial_k\Omega^{\nu\gamma}_{ij}$ |
| 603 | $-1/6$ | $\operatorname{Im}\big[\mathcal{T}^{\nu\gamma}_{i,jk}\big]$ |
| 611 | $1/6$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_i\,e^{\gamma\sigma}_j\,e^{\sigma\nu}_k\big)\big]$ |

### Block 8 · $W_{8}=v^\nu_i/D$ · $s_{8}=2$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 623 | $-1/36$ | $\partial_h\Omega^{\nu\gamma}_{jk}$ |
| 624 | $1/12$ | $T^{\nu\gamma}_{hjk}$ |
| 626 | $-1/36$ | $\operatorname{Im}\big[\mathcal{T}^{\nu\gamma}_{h,jk}\big]$ |
| 635 | $-1/12$ | $\sum_{\sigma\notin\{\nu,\gamma\}}\operatorname{Re}\big[\operatorname{tr}\!\big(e^{\nu\gamma}_j\,e^{\gamma\sigma}_h\,e^{\sigma\nu}_k\big)\big]$ |

### Block 9 · $W_{9}=H^\gamma_{hi}/D$ · $s_{9}=1$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 642 | $1/24$ | $\Omega^{\nu\gamma}_{jk}$ |

### Block 10 · $W_{10}=H^\gamma_{hk}/D$ · $s_{10}=4$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 645 | $-1/12$ | $\Omega^{\nu\gamma}_{ij}$ |

### Block 11 · $W_{11}=H^\nu_{hi}/D$ · $s_{11}=1$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 651 | $-1/24$ | $\Omega^{\nu\gamma}_{jk}$ |

### Block 12 · $W_{12}=H^\nu_{hk}/D$ · $s_{12}=4$

| Column ID | Fitted coefficient | Geometric factor |
|---:|---:|:---|
| 654 | $1/12$ | $\Omega^{\nu\gamma}_{ij}$ |

## Continuous rational fit

This run supplied the 655 named geometric columns and tensor/band roles. It fitted a common affine denominator in five raw energies, with the coefficient of E_gamma fixed to one to remove scale ambiguity. All other denominator coefficients and affine numerator coefficients were fitted from microscopic labels. A linearized rational solve initialized a nonlinear response least-squares fit with variable projection. The latter eliminates numerator coefficients by least squares at each denominator evaluation. The fitted denominator was E_gamma - E_nu within 1.74e-15 in coefficient space.

The numerator was initially expressed in the raw energies. After learning the denominator, a change of linear coordinates organized the numerator into the catalog's energy-origin and band-difference coordinates. This supplied organization, and a shared affine denominator, remain model assumptions. The run is a fixed rational-structure test. Its 47 recovered terms have exactly the same signed rational coefficients as the reference.

The relative error on held-out spectra with simultaneous derivatives was 1.8782e-15. This spectral check calibrates geometry amplitudes on separate spectra. Fresh geometry block tests gave 1.2617e-14 relative error. The end-to-end finite-q check used three fresh five-band local models, all 20 ordered pairs and all 18 independent tensor components, giving 1080 predictions and relative error 2.15166e-8. That check uses unrounded denominator parameters and rationalized geometric coefficients.

[Raw trained parameters](rational_parameters.json) · [Frozen formula](frozen.json) · [Recovery checks](comparison.json) · [End-to-end held-out errors](heldout.json)