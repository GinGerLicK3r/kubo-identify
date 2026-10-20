# Ulrich nonlinear Hall — T004 structural-identifiability handoff

This is the **next single local task** after the T003 BZ-convergence study. It does not repeat the expensive nonlinear Kubo calculation and does not try to discover Ulrich's geometric formula yet.

Scientific question:

> Given the validated Hall-projected microscopic label and an answer-blind, symmetry-compatible candidate grammar, which candidate geometric tensors are **pointwise independent**, which are redundant in a two-band model, and which become equivalent **only after BZ integration by parts**?

The task uses saved T003 N64/N96 microscopic labels, computes metric/curvature geometry independently and performs two tests:

1. structural rank on U1/U2 periodic grids;
2. geometry-only fixed-spectrum local-jet rank, a necessary condition for future coefficient tomography.

It also checks a fixed family of periodic BZ total divergences. It produces no learned coefficient functions and does not see the published answer.

Forward `TASK_ULRICH_NLHE_T004_IDENTIFIABILITY.md` and the ZIP to local Codex. Ask it to return `ULRICH_NLHE_T004_return.zip` without starting the following training stage or pushing to GitHub.

The existing cumulative project ceiling remains **900 seconds**; the latest online-reviewed use was **721.286230 seconds**. T004 allows up to **70 further seconds**, not a reset.
