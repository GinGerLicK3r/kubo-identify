"""Phase 3a Task D: three exact identities found while classifying the relations (checked here on their own).

python structure_identity.py   (from this folder; writes results/structure_identity.json)

Alt[f] is the signed sum of f over the six orderings (x, y, z) of the free letters (a, i, j); in 3D it has one
independent component (a, i, j) = (x, y, z) up to sign.
 1. Two-state curvature is not closed:
      d_a Omega^{nu gamma}_ij + d_i Omega^{nu gamma}_ja + d_j Omega^{nu gamma}_ai
        = sum_{mu != nu, gamma} Alt[Re[A^{nu gamma}_x A^{gamma mu}_y A^{mu nu}_z - A^{gamma nu}_x A^{nu mu}_y A^{mu gamma}_z]].
 2. Its word form: Alt[Tr[d_xP^gamma d_yP^nu d_zP^gamma]] = Alt[Tr[P^nu d_xP^gamma d_yP^gamma d_zP^nu]] - Alt[Tr[P^gamma d_xP^nu d_yP^nu d_zP^gamma]].
 3. The summed word of the non-elementary relations of Section 6.4:
      Tr[P^gamma d_aP^mu d_iP^mu d_jP^nu] = i A^{gamma mu}_a A^{mu nu}_i A^{nu gamma}_j   (mu, nu, gamma distinct).
Data: development models 3D n = 4, 5 (3D N = 5), every ordered band choice and (for 3) every component.
"""
import itertools
import numpy as np
from common import HERE, write
import words_rank as wr
from qgeom.geometry import multistate_forms as ms

PERMS = [(p, 1 if p in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1) for p in itertools.permutations((0, 1, 2))]


def alt(f):
    return sum(s*f(*p) for p, s in PERMS)


def rel(a, b):
    a, b = np.concatenate([np.ravel(x) for x in a]), np.concatenate([np.ravel(x) for x in b])
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(a), np.linalg.norm(b)))


def main():
    data = wr.contexts(3, 5)+wr.contexts(3, 4)
    l1, r1, l2, r2, l3, r3, size = [], [], [], [], [], [], []
    for ctx in data:
        bt = ms.band_trace
        for nu, ga in itertools.permutations(range(ctx['bands']), 2):
            rest = ms.others(ctx, nu, ga)
            l1.append(sum(ms.form(ctx, 'Omega_ab', (nu, ga), (p[1], p[2]), (p[0],)) for p in ((0, 1, 2), (1, 2, 0), (2, 0, 1))).real)
            r1.append(alt(lambda x, y, z: sum((ms.cycle(ctx, (nu, ga, m), (x, y, z))-ms.cycle(ctx, (ga, nu, m), (x, y, z))).real
                                              for m in rest)))
            size.append(ms.form(ctx, 'Omega_ab', (nu, ga), (1, 2), (0,)).real)
            l2.append(alt(lambda x, y, z: bt(ctx, ((ga, (x,)), (nu, (y,)), (ga, (z,))))))
            r2.append(alt(lambda x, y, z: bt(ctx, ((nu, ()), (ga, (x,)), (ga, (y,)), (nu, (z,))))
                          - bt(ctx, ((ga, ()), (nu, (x,)), (nu, (y,)), (ga, (z,))))))
            for mu in rest:
                for x, y, z in itertools.product(range(3), repeat=3):
                    l3.append(bt(ctx, ((ga, ()), (mu, (x,)), (mu, (y,)), (nu, (z,)))))
                    r3.append(1j*ms.cycle(ctx, (ga, mu, nu), (x, y, z)))
    out = dict(two_state_curvature_not_closed=rel(l1, r1),
               relative_size_of_left_side=float(np.linalg.norm(np.concatenate(l1))/np.linalg.norm(np.concatenate(size))),
               word_form=rel(l2, r2), summed_word_is_triple=rel(l3, r3))
    write(HERE/'results'/'structure_identity.json', out)
    print(out)


if __name__ == '__main__':
    main()
