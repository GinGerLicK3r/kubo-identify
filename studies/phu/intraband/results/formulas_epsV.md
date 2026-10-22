# Fitted formulas rewritten with eps^V (Phase 2a, Task B)

Source: `phase2a_epsv.py`. Exact rational algebra on the frozen pruned formulas (`results/formulas.md`): d^A eps^C = d^A eps^V + d^A Delta. A term "E1*E2*B" multiplies the energy jets E1, E2 and the geometric block(s) B.

## n0_xx (3 terms with eps^C, 1 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dx_epsV | 1 |

## n0_xy (4 terms with eps^C, 1 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dy_epsV | 1 |

## n0_yy (3 terms with eps^C, 1 with eps^V)

| Term | Coefficient |
|---|---|
| dy_epsV*dy_epsV | 1 |

## n1_xx (4 terms with eps^C, 1 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dxdx_epsV | 1 |

## n1_xy (8 terms with eps^C, 2 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dxdy_epsV | 1/2 |
| dxdx_epsV*dy_epsV | 1/2 |

## n1_yy (4 terms with eps^C, 1 with eps^V)

| Term | Coefficient |
|---|---|
| dxdy_epsV*dy_epsV | 1 |

## n1_xy_im (2 terms with eps^C, 1 with eps^V)

| Term | Coefficient |
|---|---|
| Omega_xy*Delta*dx_epsV | 1/2 |

## n2_xx (12 terms with eps^C, 5 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dxdxdx_epsV | 1/4 |
| dx_g_xx*Delta*dx_epsV | -1/4 |
| dxdx_epsV*dxdx_epsV | 1/4 |
| g_xx*dx_Delta*dx_epsV | -1/2 |
| g_xx*dx_epsV*dx_epsV | -1 |

## n2_xy (22 terms with eps^C, 9 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dxdxdy_epsV | 1/8 |
| dx_g_xx*Delta*dy_epsV | -1/8 |
| dx_g_xy*Delta*dx_epsV | -1/4 |
| dxdx_epsV*dxdy_epsV | 1/4 |
| dxdxdx_epsV*dy_epsV | 1/8 |
| dy_g_xx*Delta*dx_epsV | 1/8 |
| g_xx*dx_Delta*dy_epsV | -1/4 |
| g_xx*dx_epsV*dy_epsV | -1 |
| g_xx*dy_Delta*dx_epsV | -1/4 |

## n2_yy (16 terms with eps^C, 8 with eps^V)

| Term | Coefficient |
|---|---|
| dx_g_xy*Delta*dy_epsV | -1/2 |
| dxdxdy_epsV*dy_epsV | 1/4 |
| dxdy_epsV*dxdy_epsV | 1/4 |
| dy_g_xx*Delta*dy_epsV | 1/4 |
| g_xx*dy_Delta*dy_epsV | -1/2 |
| g_xx*dy_epsV*dy_epsV | -1 |
| g_xx*g_yy*Delta*Delta | 1 |
| g_xy*g_xy*Delta*Delta | -1 |

## n2_xy_im (6 terms with eps^C, 3 with eps^V)

| Term | Coefficient |
|---|---|
| Omega_xy*Delta*dxdx_epsV | 1/4 |
| Omega_xy*dx_Delta*dx_epsV | 1/4 |
| dx_Omega_xy*Delta*dx_epsV | 1/4 |

## n3_xx (19 terms with eps^C, 9 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dxdxdxdx_epsV | 1/24 |
| dx_g_xx*Delta*dxdx_epsV | -1/8 |
| dx_g_xx*dx_Delta*dx_epsV | -3/8 |
| dx_g_xx*dx_epsV*dx_epsV | -1/2 |
| dxdx_epsV*dxdxdx_epsV | 1/8 |
| dxdx_g_xx*Delta*dx_epsV | -1/8 |
| g_xx*dx_Delta*dxdx_epsV | -1/4 |
| g_xx*dx_epsV*dxdx_epsV | -1 |
| g_xx*dxdx_Delta*dx_epsV | -1/4 |

## n3_xy (44 terms with eps^C, 21 with eps^V)

| Term | Coefficient |
|---|---|
| dx_epsV*dxdxdxdy_epsV | 1/48 |
| dx_g_xx*Delta*dxdy_epsV | -1/16 |
| dx_g_xx*dx_Delta*dy_epsV | -3/16 |
| dx_g_xx*dx_epsV*dy_epsV | -1/2 |
| dx_g_xx*dy_Delta*dx_epsV | -1/8 |
| dx_g_xy*Delta*dxdx_epsV | -1/8 |
| dx_g_xy*dx_Delta*dx_epsV | -1/8 |
| dxdx_epsV*dxdxdy_epsV | 1/16 |
| dxdx_g_xx*Delta*dy_epsV | -1/16 |
| dxdx_g_xy*Delta*dx_epsV | -1/8 |
| dxdxdx_epsV*dxdy_epsV | 1/16 |
| dxdxdxdx_epsV*dy_epsV | 1/48 |
| dxdy_g_xx*Delta*dx_epsV | 1/16 |
| dy_g_xx*Delta*dxdx_epsV | 1/16 |
| dy_g_xx*dx_Delta*dx_epsV | 1/16 |
| g_xx*dx_Delta*dxdy_epsV | -1/8 |
| g_xx*dx_epsV*dxdy_epsV | -1/2 |
| g_xx*dxdx_Delta*dy_epsV | -1/8 |
| g_xx*dxdx_epsV*dy_epsV | -1/2 |
| g_xx*dxdy_Delta*dx_epsV | -1/8 |
| g_xx*dy_Delta*dxdx_epsV | -1/8 |

## n3_yy (32 terms with eps^C, 18 with eps^V)

| Term | Coefficient |
|---|---|
| dx_g_xx*dy_Delta*dy_epsV | -1/4 |
| dx_g_xx*dy_epsV*dy_epsV | -1/2 |
| dx_g_xx*g_yy*Delta*Delta | 1/2 |
| dx_g_xy*Delta*dxdy_epsV | -1/4 |
| dx_g_xy*dx_Delta*dy_epsV | -1/4 |
| dxdx_g_xy*Delta*dy_epsV | -1/4 |
| dxdxdxdy_epsV*dy_epsV | 1/24 |
| dxdxdy_epsV*dxdy_epsV | 1/8 |
| dxdy_g_xx*Delta*dy_epsV | 1/8 |
| dy_g_xx*Delta*dxdy_epsV | 1/8 |
| dy_g_xx*dx_Delta*dy_epsV | 1/8 |
| g_xx*dx_g_yy*Delta*Delta | 1/2 |
| g_xx*dxdy_Delta*dy_epsV | -1/4 |
| g_xx*dxdy_epsV*dy_epsV | -1 |
| g_xx*dy_Delta*dxdy_epsV | -1/4 |
| g_xx*g_yy*Delta*dx_Delta | 1 |
| g_xy*dx_g_xy*Delta*Delta | -1 |
| g_xy*g_xy*Delta*dx_Delta | -1 |

## n3_xy_im (24 terms with eps^C, 16 with eps^V)

| Term | Coefficient |
|---|---|
| Omega_xy*Delta*dxdxdx_epsV | 1/16 |
| Omega_xy*dx_Delta*dxdx_epsV | 1/8 |
| Omega_xy*dxdx_Delta*dx_epsV | 1/16 |
| Omega_xy*g_xx*Delta*dx_Delta | -1/8 |
| Omega_xy*g_xx*Delta*dx_epsV | -3/8 |
| T_xxx*dx_Delta*dy_epsV | -1/8 |
| T_xxx*dy_Delta*dx_epsV | 1/8 |
| T_xxx*g_xy*Delta*Delta | 1/4 |
| T_xxy*g_xx*Delta*Delta | -1/4 |
| dx_Omega_xy*Delta*dxdx_epsV | 1/8 |
| dx_Omega_xy*dx_Delta*dx_epsV | 1/8 |
| dx_Omega_xy*g_xx*Delta*Delta | -1/12 |
| dx_T_xxx*Delta*dy_epsV | -1/24 |
| dx_T_xxy*Delta*dx_epsV | 1/16 |
| dxdx_Omega_xy*Delta*dx_epsV | 7/96 |
| dy_T_xxx*Delta*dx_epsV | -1/48 |

## n4_xx (39 terms with eps^C, 22 with eps^V)

| Term | Coefficient |
|---|---|
| Lambda_xxxx*dx_Delta*dx_epsV | -7/96 |
| Lambda_xxxx*dx_epsV*dx_epsV | -1/12 |
| dx_Lambda_xxxx*Delta*dx_epsV | -1/64 |
| dx_epsV*dxdxdxdxdx_epsV | 1/192 |
| dx_g_xx*Delta*dxdxdx_epsV | -1/32 |
| dx_g_xx*dx_Delta*dxdx_epsV | -3/16 |
| dx_g_xx*dx_epsV*dxdx_epsV | -1/2 |
| dx_g_xx*dx_g_xx*Delta*Delta | 1/64 |
| dx_g_xx*dxdx_Delta*dx_epsV | -5/32 |
| dxdx_epsV*dxdxdxdx_epsV | 1/48 |
| dxdx_g_xx*Delta*dxdx_epsV | -1/16 |
| dxdx_g_xx*dx_Delta*dx_epsV | -7/64 |
| dxdx_g_xx*dx_epsV*dx_epsV | -1/8 |
| dxdxdx_epsV*dxdxdx_epsV | 1/64 |
| dxdxdx_g_xx*Delta*dx_epsV | -11/384 |
| g_xx*dx_Delta*dxdxdx_epsV | -1/16 |
| g_xx*dx_epsV*dxdxdx_epsV | -1/4 |
| g_xx*dx_g_xx*Delta*dx_Delta | 1/16 |
| g_xx*dxdx_Delta*dxdx_epsV | -1/8 |
| g_xx*dxdx_epsV*dxdx_epsV | -1/4 |
| g_xx*dxdxdx_Delta*dx_epsV | -1/16 |
| g_xx*g_xx*dx_Delta*dx_Delta | 1/16 |

## n4_xy (90 terms with eps^C, 52 with eps^V)

| Term | Coefficient |
|---|---|
| Lambda_xxxx*dx_Delta*dy_epsV | -7/192 |
| Lambda_xxxx*dx_epsV*dy_epsV | -1/12 |
| Lambda_xxxx*dy_Delta*dx_epsV | -7/192 |
| Omega_xy*dx_T_xxx*Delta*Delta | 1/48 |
| dx_Lambda_xxxx*Delta*dy_epsV | -1/128 |
| dx_Lambda_xxxy*Delta*dx_epsV | -1/96 |
| dx_epsV*dxdxdxdxdy_epsV | 1/384 |
| dx_g_xx*Delta*dxdxdy_epsV | -1/64 |
| dx_g_xx*dx_Delta*dxdy_epsV | -3/32 |
| dx_g_xx*dx_epsV*dxdy_epsV | -1/4 |
| dx_g_xx*dx_g_xy*Delta*Delta | 1/32 |
| dx_g_xx*dxdx_Delta*dy_epsV | -5/64 |
| dx_g_xx*dxdx_epsV*dy_epsV | -1/4 |
| dx_g_xx*dxdy_Delta*dx_epsV | -1/16 |
| dx_g_xx*dy_Delta*dxdx_epsV | -1/16 |
| dx_g_xx*dy_g_xx*Delta*Delta | -1/64 |
| dx_g_xx*g_xy*Delta*dx_Delta | 1/16 |
| dx_g_xy*Delta*dxdxdx_epsV | -1/32 |
| dx_g_xy*dx_Delta*dxdx_epsV | -1/16 |
| dx_g_xy*dxdx_Delta*dx_epsV | -1/32 |
| dxdx_epsV*dxdxdxdy_epsV | 1/96 |
| dxdx_g_xx*Delta*dxdy_epsV | -1/32 |
| dxdx_g_xx*dx_Delta*dy_epsV | -7/128 |
| dxdx_g_xx*dx_epsV*dy_epsV | -1/8 |
| dxdx_g_xx*dy_Delta*dx_epsV | -3/128 |
| dxdx_g_xy*Delta*dxdx_epsV | -1/16 |
| dxdx_g_xy*dx_Delta*dx_epsV | -1/16 |
| dxdxdx_epsV*dxdxdy_epsV | 1/64 |
| dxdxdx_g_xx*Delta*dy_epsV | -11/768 |
| dxdxdx_g_xy*Delta*dx_epsV | -7/192 |
| dxdxdxdx_epsV*dxdy_epsV | 1/96 |
| dxdxdxdxdx_epsV*dy_epsV | 1/384 |
| dxdxdy_g_xx*Delta*dx_epsV | 17/768 |
| dxdy_g_xx*Delta*dxdx_epsV | 1/32 |
| dxdy_g_xx*dx_Delta*dx_epsV | 1/32 |
| dy_Lambda_xxxx*Delta*dx_epsV | 1/384 |
| dy_g_xx*Delta*dxdxdx_epsV | 1/64 |
| dy_g_xx*dx_Delta*dxdx_epsV | 1/32 |
| dy_g_xx*dxdx_Delta*dx_epsV | 1/64 |
| g_xx*dx_Delta*dxdxdy_epsV | -1/32 |
| g_xx*dx_epsV*dxdxdy_epsV | -1/8 |
| g_xx*dx_g_xx*Delta*dy_Delta | 1/32 |
| g_xx*dx_g_xy*Delta*dx_Delta | -1/16 |
| g_xx*dxdx_Delta*dxdy_epsV | -1/16 |
| g_xx*dxdx_epsV*dxdy_epsV | -1/4 |
| g_xx*dxdxdx_Delta*dy_epsV | -1/32 |
| g_xx*dxdxdx_epsV*dy_epsV | -1/8 |
| g_xx*dxdxdy_Delta*dx_epsV | -1/32 |
| g_xx*dxdy_Delta*dxdx_epsV | -1/16 |
| g_xx*dy_Delta*dxdxdx_epsV | -1/32 |
| g_xx*dy_g_xx*Delta*dx_Delta | 1/32 |
| g_xx*g_xx*dx_Delta*dy_Delta | 1/16 |

## n4_yy (76 terms with eps^C, 49 with eps^V)

| Term | Coefficient |
|---|---|
| Lambda_xxxx*dy_Delta*dy_epsV | -7/96 |
| Lambda_xxxx*dy_epsV*dy_epsV | -1/12 |
| Omega_xy*dxdx_Omega_xy*Delta*Delta | 1/48 |
| Omega_xy*dy_T_xxx*Delta*Delta | 1/24 |
| dx_Lambda_xxxy*Delta*dy_epsV | -1/48 |
| dx_g_xx*dx_g_yy*Delta*Delta | 3/16 |
| dx_g_xx*dxdy_Delta*dy_epsV | -1/8 |
| dx_g_xx*dxdy_epsV*dy_epsV | -1/2 |
| dx_g_xx*dy_Delta*dxdy_epsV | -1/8 |
| dx_g_xx*g_xy*Delta*dy_Delta | 1/8 |
| dx_g_xx*g_yy*Delta*dx_Delta | 1/2 |
| dx_g_xy*Delta*dxdxdy_epsV | -1/16 |
| dx_g_xy*dx_Delta*dxdy_epsV | -1/8 |
| dx_g_xy*dx_g_xy*Delta*Delta | -3/16 |
| dx_g_xy*dxdx_Delta*dy_epsV | -1/16 |
| dxdx_g_xx*dy_Delta*dy_epsV | -3/64 |
| dxdx_g_xx*dy_epsV*dy_epsV | -1/8 |
| dxdx_g_xx*g_yy*Delta*Delta | 1/8 |
| dxdx_g_xy*Delta*dxdy_epsV | -1/8 |
| dxdx_g_xy*dx_Delta*dy_epsV | -1/8 |
| dxdxdx_g_xy*Delta*dy_epsV | -7/96 |
| dxdxdxdxdy_epsV*dy_epsV | 1/192 |
| dxdxdxdy_epsV*dxdy_epsV | 1/48 |
| dxdxdy_epsV*dxdxdy_epsV | 1/64 |
| dxdxdy_g_xx*Delta*dy_epsV | 17/384 |
| dxdy_g_xx*Delta*dxdy_epsV | 1/16 |
| dxdy_g_xx*dx_Delta*dy_epsV | 1/16 |
| dy_Lambda_xxxx*Delta*dy_epsV | 1/192 |
| dy_g_xx*Delta*dxdxdy_epsV | 1/32 |
| dy_g_xx*dx_Delta*dxdy_epsV | 1/16 |
| dy_g_xx*dx_g_xy*Delta*Delta | 1/16 |
| dy_g_xx*dxdx_Delta*dy_epsV | 1/32 |
| dy_g_xx*dy_g_xx*Delta*Delta | -3/64 |
| g_xx*dx_g_xy*Delta*dy_Delta | -1/8 |
| g_xx*dx_g_yy*Delta*dx_Delta | 1/2 |
| g_xx*dxdx_g_yy*Delta*Delta | 1/8 |
| g_xx*dxdxdy_Delta*dy_epsV | -1/16 |
| g_xx*dxdxdy_epsV*dy_epsV | -1/4 |
| g_xx*dxdy_Delta*dxdy_epsV | -1/8 |
| g_xx*dxdy_epsV*dxdy_epsV | -1/4 |
| g_xx*dy_Delta*dxdxdy_epsV | -1/16 |
| g_xx*dy_g_xx*Delta*dy_Delta | 1/16 |
| g_xx*g_xx*dy_Delta*dy_Delta | 1/16 |
| g_xx*g_yy*Delta*dxdx_Delta | 1/4 |
| g_xx*g_yy*dx_Delta*dx_Delta | 1/4 |
| g_xy*dx_g_xy*Delta*dx_Delta | -1 |
| g_xy*dxdx_g_xy*Delta*Delta | -1/4 |
| g_xy*g_xy*Delta*dxdx_Delta | -1/4 |
| g_xy*g_xy*dx_Delta*dx_Delta | -1/4 |

## n4_xy_im (53 terms with eps^C, 36 with eps^V)

| Term | Coefficient |
|---|---|
| Omega_xy*Delta*dxdxdxdx_epsV | 1/96 |
| Omega_xy*dx_Delta*dxdxdx_epsV | 1/32 |
| Omega_xy*dxdx_Delta*dxdx_epsV | 1/32 |
| Omega_xy*dxdx_g_xx*Delta*Delta | -1/32 |
| Omega_xy*dxdxdx_Delta*dx_epsV | 1/96 |
| Omega_xy*g_xx*Delta*dxdx_Delta | -1/16 |
| Omega_xy*g_xx*Delta*dxdx_epsV | -3/16 |
| Omega_xy*g_xx*dx_Delta*dx_Delta | -1/16 |
| Omega_xy*g_xx*dx_Delta*dx_epsV | -3/16 |
| T_xxx*dx_Delta*dxdy_epsV | -1/16 |
| T_xxx*dxdx_Delta*dy_epsV | -1/16 |
| T_xxx*dxdy_Delta*dx_epsV | 1/16 |
| T_xxx*dy_Delta*dxdx_epsV | 1/16 |
| T_xxx*g_xy*Delta*dx_Delta | 1/2 |
| T_xxx*g_xy*Delta*dx_epsV | 3/4 |
| T_xxy*g_xx*Delta*dx_Delta | -1/2 |
| T_xxy*g_xx*Delta*dx_epsV | -3/4 |
| dx_Omega_xy*Delta*dxdxdx_epsV | 1/32 |
| dx_Omega_xy*dx_Delta*dxdx_epsV | 1/16 |
| dx_Omega_xy*dx_g_xx*Delta*Delta | -1/32 |
| dx_Omega_xy*dxdx_Delta*dx_epsV | 1/32 |
| dx_Omega_xy*g_xx*Delta*dx_Delta | -11/48 |
| dx_Omega_xy*g_xx*Delta*dx_epsV | -7/16 |
| dx_T_xxx*Delta*dxdy_epsV | -1/48 |
| dx_T_xxx*dx_Delta*dy_epsV | -1/12 |
| dx_T_xxx*dy_Delta*dx_epsV | 1/16 |
| dx_T_xxy*Delta*dxdx_epsV | 1/32 |
| dx_T_xxy*dx_Delta*dx_epsV | 1/32 |
| dxdx_Omega_xy*Delta*dxdx_epsV | 7/192 |
| dxdx_Omega_xy*dx_Delta*dx_epsV | 7/192 |
| dxdx_T_xxx*Delta*dy_epsV | -1/48 |
| dxdx_T_xxy*Delta*dx_epsV | 1/32 |
| dxdxdx_Omega_xy*Delta*dx_epsV | 1/64 |
| dxdy_T_xxx*Delta*dx_epsV | -1/96 |
| dy_T_xxx*Delta*dxdx_epsV | -1/96 |
| dy_T_xxx*dx_Delta*dx_epsV | -1/96 |

