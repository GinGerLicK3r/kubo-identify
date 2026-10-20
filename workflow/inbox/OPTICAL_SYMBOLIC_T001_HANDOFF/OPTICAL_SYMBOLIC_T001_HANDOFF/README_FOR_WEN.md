# Optical symbolic discovery — what to forward

Forward **only** this package and particularly `TASK_OPTICAL_SYMBOLIC_T001.md` to local Codex.

This is the next research checkpoint after accepted optical T001 tomography and the failed spline/rational interpolation development tasks. Its goal is **a compact formula**, not another smooth numerical approximation.

Two independently measured optical coefficient functions are supplied as numerical tables:

```text
C_L(Delta,omega) — longitudinal g_xx coefficient
C_H(Delta,omega) — Hall Omega_xy coefficient
eta = 0.12 (fixed)
```

Codex must search them **separately** using only `+,-,*,/` and fitted constants, with a generic expression-tree search plus rational-polynomial reconstruction. It must not be given the online-derived coefficient formula.

The same generic symbolic engine should later work on Mitscherling, Xiang, or other Kubo-derived coefficient tables without rewriting the code.

Only if both symbolic expressions pass strict coefficient and reconstructed raw-response gates may the local agent freeze them and open the reserved optical spectral/jet/Hamiltonian tests. Previously exposed T002R/T003 development data are not fresh tests.

The numerical budget from the last review is `662.9472033 / 900 seconds`; this new task permits **at most 110 additional scientific-command seconds** under the unchanged 900-second ceiling. Verify the live local ledger first.

**Requested return:** `OPTICAL_SYMBOLIC_T001_return.zip`.
