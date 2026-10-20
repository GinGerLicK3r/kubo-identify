# Perturbative order, time reversal and interpretation

This is a **proof checklist** for local; it is not a final-magnetization answer.

Let `E` abbreviate uniform `E_x`, with coefficient convention (not derivatives divided by factorials):

\[
\widetilde m_{n,z}(k,E)=m_{0,n}(k)+E m_{1,n}(k)+E^2 m_{2,n}(k)+\cdots,
\]
\[
f_n(k,E)=f_{0,n}(k)+E f_{1,n}(k)+E^2f_{2,n}(k)+\cdots.
\]

For the source-defined magnetization `M=\sum_n\int \widetilde m_n f_n`, the complete formal `E²` coefficient is

\[
M_z^{(2)}=\sum_n\int_{BZ}[dk] (m_0 f_2+m_1 f_1+m_2 f_0).
\]

A calculation of `m1 f1` only is automatically a **well-defined tau-linear sector**, but not automatically the entire quadratic coefficient.

### Time-reversal route to integrated completeness

For an actual spinless-TR-symmetric, nondegenerate model:

1. Verify `H(k)=H^*(-k)` in a *fixed orbital embedding* and map the band labels under TR.
2. Prove how the **field-dressed local packet** transforms. A static electric field is TR-even; orbital moment is TR-odd. Under this specific preparation, test/derive whether each equilibrium field coefficient `m_r` is odd under `k -> -k` for all `r`. This cannot be concluded merely from the label of the final paper result.
3. From homogeneous RTA, derive `f0,f2` even and `f1` odd under the same pairing, with the same `mu,T,tau` and fixed field sign.
4. Check any field-dependent integration measure and band-energy correction assumed in the source theory; document if omitted.
5. Only **after these proofs** may `int m0 f2` and `int m2 f0` be shown to vanish while `int m1 f1` can survive. No term may be set to zero pointwise for convenience.
6. For models lacking valid spinless TR, give only the `m1 f1` sector unless `m2` is actually constructed.

The source's leading-order wave-packet moment and Boltzmann occupation can then yield a well-defined `E²` contribution without pretending to know an uncomputed `m2` pointwise.

### Fixed-field derivative check

If the paper's S28 indeed implies a mixed energy derivative, derive

\[
\chi_{n,zx}(k)=[E_x]m_{n,z}(k,E_x)
\]

using a precisely defined packet energy and external B source. The operator construction and derivatives should keep the physical packet center fixed/updated according to the paper's convention.

Test the two derivative orders only when smooth differentiability and packet preparation justify their commutation. A Maxwell-type mixed derivative is **not a free identity between differently prepared states**.

### Sign conventions

- Electron charge is `-e` with `e>0`.
- The magnetic moment is conjugate to `B`, but sign depends on whether energy convention is `delta E=-m B`.
- A static electric scalar potential has gauge/origin dependence; the physically centered packet energy and its cross derivative must be checked for origin independence.
- Do not assume numerical use of `e=hbar=1` removes the need to track charge signs and `1/2` factors.

### Interpretation labels

- `FIELD_LINEAR_ORBITAL_MOMENT_SOURCE_DEFINED`: wave-packet/S28 construction successfully computes m1.
- `RTA_TAU_LINEAR_E2_SECTOR`: m1 f1 computed; integrated cancellation of other sectors unproven.
- `TR_INTEGRATED_E2_WITHIN_SOURCE_APPROXIMATION`: m1 f1 plus explicit TR proof of other integrated sectors, for the **paper's adopted moment-times-occupation approximation**.
- `FULL_PHYSICAL_ORBITAL_MAGNETIZATION`: **not authorized** by this task. It could require extra modern-theory terms/other preparation information.
