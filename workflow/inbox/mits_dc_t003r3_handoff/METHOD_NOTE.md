# METHOD_NOTE — T003R3

T003R2 failed for an instructive reason: a coefficient model may have excellent error on a sparse set of spectral nodes while being unusable between those nodes or near an unsupported boundary.

For formula discovery, the coefficient learner must therefore be treated as a function approximator over a declared domain, not as a regression model over a finite table.

The revised generic protocol is:

\[
\text{Kubo tomography}
\rightarrow
\text{dependency selection}
\rightarrow
\text{continuous-domain sampling}
\rightarrow
\text{dynamic-range-aware smooth learning}
\rightarrow
\text{continuous spectral test}
\rightarrow
\text{fresh Hamiltonian transfer}.
\]

Two principles are added:

1. **coverage**: never predict outside actually measured coefficient support;
2. **relative tail fidelity**: when a positive coefficient spans many decades, allow a generic log-positive representation so tiny but physically important tails are not overwhelmed by peak-scale absolute loss.

Neither principle contains the Mitscherling answer.
