# README FOR WEN

Forward `TASK_MITS_DC_T003_SMOOTH_COEFF.md` to the local Codex/verifier.

This task changes the project base model from:

```text
manual energy functions × structural features -> LASSO
```

to:

```text
raw spectral coordinates + structural features
-> smooth coefficient surfaces C_a(s)
-> group-sparse structural selection
```

For Mitscherling T003 the learner sees only:

```text
spectral coordinates:
    xi_bar = (E_plus + E_minus)/2 - mu
    gap    = E_plus - E_minus

structural channels:
    v_plus_x^2
    v_minus_x^2
    g_xx
    g_yy   (decoy)
    g_xy   (decoy)
```

It is forbidden to receive `gap^2`, `1/gap`, `Ipp`, `Ipm`, or the known final formula.

The output should be numerical coefficient surfaces. Symbolic distillation comes later, after the surfaces are frozen.

Requested return:

```text
MITS_DC_T003_return.zip
```
