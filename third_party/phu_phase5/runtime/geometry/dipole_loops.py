"""Dipole loops and the fourth-order multi-state objects as exact projector traces (Phase 4a, Task A).

Definitions follow docs/notes/CONVENTIONS.md v12, Section 3b. Band labels are code indices of energy-ordered
bands; momentum indices are axis numbers. Every object is an expression of multistate_invariants (a list of
trace terms), or a polynomial in such expressions, so momentum derivatives are exact by the Leibniz rule.

  e_op       e^{ab}_i = i P^a d_iP^b P^b, as an operator expression (a product without the trace)
  loop       Tr[d^{D0} e^{b0 b1}_{i0} d^{D1} e^{b1 b2}_{i1} ... d^{D(m-1)} e^{b(m-1) b0}_{i(m-1)}]; consecutive
             bands distinct, repeated bands allowed otherwise. Its derivative count is m + sum |D_r|.
  loop2      W^{ab}_ij = Tr[e^{ba}_i e^{ab}_j]                                (count 2)
  loop2_dd   Tr[e^{ba}_i d_x d_y e^{ab}_j]                                     (J3 trace, count 4)
  loop2_d_d  Tr[d_x e^{ba}_i d_y e^{ab}_j]                                     (J4 trace, count 4)
  loop3      Tr[e^{ab}_x e^{bl}_i e^{la}_k]                                    (the triple, count 3)
  loop3_d    Tr[e^{ab}_x e^{bl}_i d_y e^{la}_k]                                (J6 trace, count 4)
  loop4      Tr[e^{ab}_x e^{bl}_i e^{lm}_k e^{ma}_w]                           (J7 trace, count 4)
  loop4_short  Tr[P^a d_xP^b d_iP^l d_kP^m d_wP^a], the same number by band selection (distinct bands)
Covariant forms (projector-only, from J3, J4, J6; no gauge fixing), as polynomials:
  A_nab2A    A^{ba}_i nabla_y nabla_x A^{ab}_j = loop2_dd(x, y) - (Q^a_{yx} + Q^b_{xy}) Q^{ab}_ij
  nabA_nabA  nabla_x A^{ba}_i nabla_y A^{ab}_j = loop2_d_d(x, y) + (Q^a_{xy} + Q^b_{yx}) Q^{ab}_ij
  AA_nabA    A^{ab}_x A^{bl}_i nabla_y A^{la}_k = loop3_d
with Q^a_{xy} = Tr[P^a d_xP^a d_yP^a] and Q^{ab}_ij = Tr[P^b d_iP^a d_jP^b]. No physical names are given here:
the user names these objects.

A polynomial is a list of (coefficient, (expr, expr, ...)): the sum of coefficient times the product of the
traces. evaluate_poly evaluates it on a multiband_jets context.
"""
import numpy as np
from . import multistate_invariants as mi


def e_op(a, b, i):
    """e^{ab}_i as an operator expression. Loops and the J1-J8 forms are dipole forms: distinct bands only (v14)."""
    if a == b:
        raise ValueError('dipole loops need adjacent bands to differ')
    return [(1j, ((a, ()), (b, (i,)), (b, ())))]


def op_product(*ops):
    out = [(1, ())]
    for op in ops:
        out = [(c*d, f+g) for c, f in out for d, g in op]
    return mi.simplify(out)


def loop(bands, indices, derivatives=None):
    """Tr[d^{D0} e^{b0 b1}_{i0} ... d^{D(m-1)} e^{b(m-1) b0}_{i(m-1)}] as an expression."""
    m = len(bands)
    derivatives = derivatives or ((),)*m
    ops = [mi.derivative(e_op(bands[r], bands[(r+1) % m], indices[r]), tuple(derivatives[r])) for r in range(m)]
    return op_product(*ops)


def count(bands, derivatives=None):
    return len(bands)+sum(len(d) for d in (derivatives or ()))


def loop2(a, b, i, j):
    return loop((b, a), (i, j))


def loop2_dd(a, b, i, x, y, j):
    return loop((b, a), (i, j), ((), (x, y)))


def loop2_d_d(a, b, x, i, y, j):
    return loop((b, a), (i, j), ((x,), (y,)))


def loop3(a, b, l, x, i, k):
    return loop((a, b, l), (x, i, k))


def loop3_d(a, b, l, x, i, y, k):
    return loop((a, b, l), (x, i, k), ((), (), (y,)))


def loop4(a, b, l, m, x, i, k, w):
    return loop((a, b, l, m), (x, i, k, w))


def loop4_short(a, b, l, m, x, i, k, w):
    return [(1, ((a, ()), (b, (x,)), (l, (i,)), (m, (k,)), (a, (w,))))]


def Q_single(a, x, y):
    return mi.single('Q2', a, (x, y))


def Q_pair(a, b, i, j):
    return mi.two_state('Q2_ab', a, b, (i, j))


def A_nab2A(a, b, i, x, y, j):
    """A^{ba}_i nabla_y nabla_x A^{ab}_j (J3)."""
    return [(1, (loop2_dd(a, b, i, x, y, j),)), (-1, (Q_single(a, y, x), Q_pair(a, b, i, j))),
            (-1, (Q_single(b, x, y), Q_pair(a, b, i, j)))]


def nabA_nabA(a, b, x, i, y, j):
    """nabla_x A^{ba}_i nabla_y A^{ab}_j (J4)."""
    return [(1, (loop2_d_d(a, b, x, i, y, j),)), (1, (Q_single(a, x, y), Q_pair(a, b, i, j))),
            (1, (Q_single(b, y, x), Q_pair(a, b, i, j)))]


def AA_nabA(a, b, l, x, i, y, k):
    """A^{ab}_x A^{bl}_i nabla_y A^{la}_k (J6)."""
    return [(1, (loop3_d(a, b, l, x, i, y, k),))]


def evaluate_poly(ctx, poly):
    out = 0
    for c, exprs in poly:
        v = c
        for e in exprs:
            v = v*mi.evaluate(ctx, e)
        out = out+v
    return out


def evaluate(ctx, expr):
    return mi.evaluate(ctx, expr)
