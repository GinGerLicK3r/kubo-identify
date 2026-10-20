# Paper method and permitted source map

**Bibliographic source**: Xiao-Bin Qiang, Xiaoxiong Liu, Hai-Zhou Lu, X. C. Xie, *Quantum Christoffel Nonlinear Magnetization*, Phys. Rev. Lett. **136**, 056302 (2026), DOI `10.1103/4kmy-59l9`; matching arXiv preprint `2602.03597v1`.

## What is independently confirmed from the paper's main text

- **Main Eq. (1):** the **source-defined** orbital magnetization sums the field-corrected orbital moment against a nonequilibrium band occupation. Both change under the electric drive.
- **Text immediately after Eq. (1):** occupation comes from a Boltzmann equation; the moment uses wave-packet dynamics to **leading order in electric field**. This does not itself prove the complete `E²` order accounting.
- **Main Eqs. (2)–(3) and (6)–(8):** final geometric/magnetoelectric response equations. **Forbidden as local label instructions or regression targets**. Reserved for independent online/post-freeze comparison.

Official main text: https://arxiv.org/html/2602.03597 .

## Supplemental equations — descriptions grounded in the prior T001 local source audit

The previous T001 executor obtained an official arXiv source archive and reported a 15-page `Supp.pdf` (SHA-256 `45dd4d641fe6214fae802f0aeebbe7d76e9da5253dc58e23edfc56d27c8b96cd`). The complete supplement is **not bundled** in this package. These are **audited locations and descriptions, not transcriptions of the equations**.

| Location | Reported content | How it may be used |
|---|---|---|
| Supplement SI.A, S1–S4 | magnetic vector-potential perturbation | Derive the B coupling and packet operator |
| Supplement SI.A, S5, S13, S17–S18 | first-order magnetic interband wave-packet mixing | Implement and check B-dressed packet normalization |
| Supplement SI.A, S8 | full position operator, including momentum derivative and connection | Compute expectation and correct packet center |
| Supplement SI.A, S19–S20 | first-order B-induced wave-packet center shift | Extract the physical shift before geometric reorganization |
| Supplement SI.B, S28 | relation between electric-field orbital-moment correction and an energy/center-shift construction involving the preceding B packet | Reconstruct and prove mixed EB sign/normalization and definition |
| Supplement SII, S35–S42 | RTA distribution, driving-field expansion | Implement `f1`; document `f2` and TR pairing |
| Supplement SI.A, S21–S27 | intermediate geometry reorganization encountered in T001 | **Quarantined**; do not copy into raw-label algorithm |
| Supplement SIII and later answer sections | final nonlinear-magnetization expression and material examples | **Forbidden** for construction/feature selection |

The local executor must **open the actual permitted equations**, define symbols, and distinguish source expressions from independently derived consequences. If S28 requires one of S21–S27 for interpretation, record the minimum unavoidable exposure and mark the result `source-assisted`; do not put a final geometric contraction into the raw label code.

## What the source does NOT establish merely by citation

- That `-partial_B partial_E energy` equals an arbitrary centered electric-packet moment without additional assumptions.
- That the paper's leading-in-E moment automatically includes every complete physical `m2` contribution.
- That integrand equality follows from integrated TR or integration-by-parts cancellation.
- That a two-band lattice Hamiltonian plus energies alone fixes orbital embedding and magnetic-coupling details.

These must be established by the task's derivation and controls or explicitly left unverified.
