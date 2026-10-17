# METHOD NOTE — Why coefficient tomography is the correct revision

The failed T003 tried to infer whole coefficient surfaces directly from

\[
Y_i=\sum_a C_a(s_i)G_{ia}
\]

using only three training Hamiltonians.

That combines two inverse problems:

1. separating correlated structural channels \(G_a\);
2. fitting the spectral functions \(C_a\).

The revision solves them sequentially.

At fixed spectrum, many independent local current/Hamiltonian jets give

\[
\mathbf y = G\mathbf C.
\]

When \(G\) is deliberately well conditioned, \(\mathbf C\) is directly measurable from raw Kubo data.

The ML problem then becomes ordinary functional learning:

\[
(\xi_+,\xi_-)\mapsto C_a.
\]

This is cleaner, easier to validate, and much harder for one coefficient surface to compensate for another.

Using \(\xi_\pm=E_\pm-\mu\) instead of \((\bar\xi,\Delta)\) is not answer leakage. It is merely an invertible change of raw spectral coordinates. It aligns the important Fermi-level regions \(\xi_\pm\approx0\) with coordinate axes.

The internal asinh warp is likewise numerical conditioning, analogous to using a logarithmic grid near a resonance. It does not supply the unknown response formula.
