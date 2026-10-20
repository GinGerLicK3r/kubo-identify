"""Finite open embedded lattices; site labels never stand in for Bloch momentum."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class EmbeddedLattice:
    hamiltonian: np.ndarray
    positions: np.ndarray
    metadata: dict

    @property
    def position_operators(self):
        return tuple(np.diag(self.positions[:, i]) for i in range(2))


def open_rectangular_lattice(size, orbital_positions, onsite, hoppings):
    """H[R+delta,a;R,b]=T_delta[a,b], then add its Hermitian conjugate.

    Cell order is y outer, x inner, then orbital; centered cell coordinates.
    Directed nonzero displacements must contain neither duplicates nor opposites.
    """
    lx, ly = size
    if any(int(v) != v or v < 1 for v in size):
        raise ValueError('Require positive integer cell counts')
    positions = np.asarray(orbital_positions, dtype=float)
    hcell = np.asarray(onsite, dtype=complex)
    n = len(positions)
    if positions.shape != (n, 2) or hcell.shape != (n, n):
        raise ValueError('Inconsistent orbital embedding and onsite matrix')
    if not np.isfinite(positions).all() or not np.isfinite(hcell).all():
        raise ValueError('Nonfinite lattice input')
    if not np.allclose(hcell, hcell.conj().T, rtol=0, atol=1e-12):
        raise ValueError('Non-Hermitian onsite matrix')
    h = np.zeros((lx*ly*n, lx*ly*n), dtype=complex)
    coords = []
    def block(x, y): return slice(n*(y*lx+x), n*(y*lx+x+1))
    for y in range(ly):
        for x in range(lx):
            h[block(x,y), block(x,y)] = hcell
            coords.extend(positions + [x-(lx-1)/2, y-(ly-1)/2])
    seen = set()
    for displacement, matrix in hoppings:
        dx, dy = displacement
        if (dx,dy)==(0,0) or (dx,dy) in seen or (-dx,-dy) in seen:
            raise ValueError('Ambiguous directed hopping convention')
        if int(dx)!=dx or int(dy)!=dy: raise ValueError('Integer displacement required')
        seen.add((dx,dy))
        t = np.asarray(matrix, dtype=complex)
        if t.shape != (n,n) or not np.isfinite(t).all(): raise ValueError('Invalid hopping')
        for y in range(ly):
            for x in range(lx):
                if 0<=x+dx<lx and 0<=y+dy<ly:
                    a,b=block(x+dx,y+dy),block(x,y)
                    h[a,b]+=t;h[b,a]+=t.conj().T
    return EmbeddedLattice(h,np.asarray(coords),dict(representation_kind='finite_sample_total',
        size=list(size),boundary='open',cell_order='y,x,orbital',area=lx*ly,
        bond_paths='straight embedded segments',centered_cell_coordinates=True))
