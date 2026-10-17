# METHOD_NOTE

The crucial observation from T003R is data-derived, not source-derived.

The tomographically measured coefficient table shows that different physical channels need not depend on the same number of spectral variables.

Forcing all outputs into an equally flexible two-dimensional surface wastes statistical/numerical capacity and can make an otherwise simple coefficient harder to interpolate.

The revised base methodology is therefore:

\[
\text{raw Kubo}
\rightarrow
\text{coefficient tomography}
\rightarrow
\text{spectral-variable selection}
\rightarrow
\text{smooth function learning}.
\]

This is analogous to sparsity, but at the level of **which raw spectral variables a function depends on**, not at the level of hand-proposed energy functions.

No \(1/\Delta\), \(\Delta^2\), Lorentzian weight, Fermi derivative, or paper formula is supplied.

For a future observable with spectral variables
\((s_1,\ldots,s_p)\), the same machinery can compare selected subsets of those raw variables, subject to a bounded combinatorial policy.
