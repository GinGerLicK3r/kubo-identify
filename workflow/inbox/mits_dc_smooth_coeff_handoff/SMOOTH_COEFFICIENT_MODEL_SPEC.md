# SMOOTH_COEFFICIENT_MODEL_SPEC

## Purpose

This file records the method that should become the default functional-discovery layer of the GitHub package.

The central representation is

\[
Y(\mathbf k)=\sum_a C_a(\mathbf s(\mathbf k))G_a(\mathbf k),
\]

where:

- \(Y\) is generated independently from a raw Kubo/reference calculation;
- \(G_a\) are manually supplied structural/geometric channels;
- \(\mathbf s\) are raw spectral coordinates;
- \(C_a\) are unknown smooth functions learned from data.

The model must not require a manually enumerated list of candidate energy functions.

## Why this replaces energy-power LASSO as the base model

Sparse energy-basis regression answers:

> Which supplied energy function is best?

The smooth coefficient model answers:

> What smooth function of the raw spectral variables is required by the data?

LASSO remains a useful baseline and later symbolic-basis check, but it is not the primary functional-discovery method.

## Architecture

For two spectral coordinates \(s_1,s_2\),

\[
C_a(s_1,s_2)
=
\mathbf b(s_1,s_2)^T\theta_a,
\]

with tensor-product cubic B-splines.

Then

\[
Y_i=\sum_aG_{ia}\mathbf b_i^T\theta_a
\]

is linear in all trainable spline coefficients. This preserves convex optimization and makes the learned coefficient surfaces directly inspectable.

## Regularization

Use two independent priors:

1. **smoothness**: second-difference roughness penalty within every coefficient surface;
2. **structural sparsity**: group-L2 penalty over the entire coefficient surface associated with one structural channel.

Never impose sparsity on individual spline basis functions as a proxy for physical structure.

## Validation philosophy

Separate:

- interpolation/prediction accuracy;
- structural-channel activity;
- coefficient-surface stability;
- numerical backend stability;
- eventual symbolic simplicity.

Do not turn a good response fit into an exact formula claim.

## Later stages, not this task

After T003 is accepted:

1. symbolic distillation of the frozen coefficient surfaces using a generic grammar;
2. fresh raw-Kubo verification of the symbolic candidate;
3. analytical derivation/proof if possible;
4. extension of the spectral input from \((\bar\xi,\Delta)\) at fixed \(T,\Gamma\) to \((\bar\xi,\Delta,T,\Gamma)\);
5. reuse the same framework on other Kubo observables.
