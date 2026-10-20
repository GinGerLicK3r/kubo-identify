# QCNM paper-route T001R — note for the project owner

This package **revises the blocked QCNM_SEMI_T001 checkpoint**, rather than starting a second discovery project.

**Reason for revision.** The previous ticket required an independently constructed electric-field-dressed *centered* wave packet. The authors' supplementary method instead begins with a **magnetic-field-perturbed wave packet** and its physical position shift, and subsequently relates that calculation to the **electric-field correction of orbital moment**. This is the method to audit and implement first. The equivalence of the mixed-perturbation observable and the paper-defined moment must be derived from its operator construction, not assumed from the final geometric expression.

**What is intentionally not passed to local:** the paper's nonlinear Christoffel equation, any final contracted metric derivatives, fitted numerical weights, and all source-result comparisons. The four allowed geometric feature families remain `{g_ij, Omega_ij, partial_l g_ij, partial_l Omega_ij}`, but **no geometric fitting occurs in this task**.

**What local must deliver now:** source-grounded derivation and, only if valid, a minimal independent operator-based implementation of the field-linear orbital moment `m1`, a separately constructed relaxation-time coefficient `f1`, and the well-defined source-sector `m1*f1`. It must decide whether the full integrated quadratic result follows by an explicit spinless-TR cancellation or must remain labeled a truncated sector. If the source does not establish a defensible operator-level mapping, it must return a clearly evidenced blocker again.

Forward **`TASK_QCNM_SEMI_T001R_PAPER_CONSTRUCTION.md`** together with this whole folder. Expected return: `QCNM_SEMI_T001R_return.zip`. Do not push to GitHub without separate permission.

Primary paper: Xiao-Bin Qiang et al., *Quantum Christoffel Nonlinear Magnetization*, PRL 136, 056302 (2026), DOI `10.1103/4kmy-59l9`, preprint `arXiv:2602.03597v1`.
