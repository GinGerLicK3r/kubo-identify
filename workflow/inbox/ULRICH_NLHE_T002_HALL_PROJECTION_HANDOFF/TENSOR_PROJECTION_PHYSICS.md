# Quadratic conductivity — raw tensor and Hall projection (no geometric answer)

## Definitions

Let `sigma[a,b,c](k)` denote the second-order nonlinear conductivity calculated pointwise from the raw source Eq. (2), where the source already symmetrizes `b,c`.

For a real applied electric field `E`, the second-order current is

\[
j_a^{(2)}(k,E)=\sum_{b,c}\sigma^{a;bc}(k)E_bE_c.
\]

The cubic power density is

\[
P^{(3)}(k,E)=E_aj_a^{(2)}=\sigma^{a;bc}E_aE_bE_c.
\]

Because `E_a E_b E_c` is totally symmetric, only the fully symmetric part of `sigma` enters the contraction. The algebraic decomposition is

\[
(P_O\sigma)^{a;bc}=\sigma^{(abc)}
 =\frac13(\sigma^{a;bc}+\sigma^{b;ca}+\sigma^{c;ab}),
\qquad P_H=I-P_O.
\]

The factor 1/3 follows from the already imposed `b,c` exchange symmetry. There is **no** `1/6` remaining in the three-term expression; using a generic six-permutation average gives the same result.

### Consequences to prove and test

- `P_O` and `P_H` are complementary linear idempotent projectors on the space of tensors symmetric in b,c.
- `P_O sigma` is fully symmetric in all three indices.
- `P_O(P_H sigma)=0`.
- `E_a(P_H sigma)^{a;bc} E_b E_c=0` identically for all real E.
- Projection commutes with BZ integration because it is linear in tensor indices.

In 2D with axes x=0, y=1, writing `A=sigma[y,x,x]` and `B=sigma[x,x,y]=sigma[x,y,x]`, we have

\[
(P_O\sigma)^{y;xx}=\frac13(A+2B),\quad
(P_H\sigma)^{y;xx}=\frac23(A-B),\quad
(P_H\sigma)^{x;xy}=\frac13(B-A).
\]

Thus `sigma_H[x,x,y]= - sigma_H[y,x,x]/2`.

## Important conventions

- All identities apply **pointwise** to the chosen tensor representation, not just to a BZ integral.
- `sigma_H` is the nonlinear Hall tensor in the operational sense of **zero cubic electric-field power contraction**. That does not imply that all physical dissipation is absent beyond the chosen approximation.
- A transverse full-tensor component need not itself be Hall-only.
- The source Kubo kernel has a contact term `Hbc` and ordered noncommuting matrix factors. Neither tensor projection nor symmetrization licenses dropping any of those.
- The spectral-density normalization choice inherited from T001 is explicitly provisional.
- The original source's finite-temperature and BZ-convergence limitations remain unchanged.

## Published source reference, limited to the tensor distinction

Ulrich, Mitscherling, Classen and Schnyder, *Phys. Rev. B* 113, L201107 (2026), DOI `10.1103/4z8z-4kch`: main microscopic Eq. (2) and supplemental subsection S4.1 describe the Ohmic/Hall tensor distinction.

The paper's Eq. (4), Table I, and explicit geometric decomposition are **not** inputs to this task.
