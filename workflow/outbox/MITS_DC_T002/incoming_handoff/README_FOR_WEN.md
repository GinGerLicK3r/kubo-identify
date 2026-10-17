# What to send local

Send the local Codex/verifier `TASK_MITS_DC_T002_GEOMETRY_BACKEND.md`.

This task does **not** redo the Kubo experiment. It keeps the raw labels fixed and changes only how the geometric candidate features are computed.

The key comparison is:

```text
old: projector finite differences -> gxx -> sparse fit
new: spectral projector derivative from dH/dk -> gxx -> same sparse fit
```

If the extra `Ipm_D1_gxx` coefficient collapses while prediction quality is preserved, that is strong evidence it was compensating the finite-difference metric error. If it does not collapse, we do not delete it; the next task would be a genuine multi-resolution coefficient extrapolation.
