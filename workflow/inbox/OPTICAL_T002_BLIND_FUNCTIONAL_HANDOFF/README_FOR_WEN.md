# Optical functional discovery — next local checkpoint

This packet starts where the **accepted OPTICAL_T001** stopped.

T001 established raw optical Kubo labels and six-channel coefficient tomography at four exposed spectra. T002 will learn the **continuous gap/frequency-dependent coefficient functions**, then run a fully frozen test on reserved spectral points and two new periodic two-band Hamiltonians.

Core model:

\[
Y_t(k,\omega)=\sum_{a=1}^{6}C_{t,a}(\Delta(k),\omega;\eta=0.12)G_a(k),
\quad t\in\{L,H\}.
\]

The learner receives no candidate optical energy-weight functions and no published answer. It must reuse the common tomography and spline engine. The initial six structural channels are unchanged.

**Main instruction:** `TASK_OPTICAL_T002_BLIND_FUNCTIONS.md`.

**Resource warning:** The project has only about 11.905 seconds left under its existing 600-second scientific-command ceiling. The complete run requires separately approving the proposed increase to 700 seconds (maximum 75 new task seconds). The approval wording is in `NUMERICAL_BUDGET_AND_APPROVAL.md`.

**Expected return:** `OPTICAL_T002_return.zip`.

After scientific review of the frozen function and new-Hamiltonian tests, online can compare the numerical result with the literature and decide whether symbolic distillation is warranted. That comparison is deliberately not part of the local packet.
