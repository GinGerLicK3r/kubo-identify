# Ported with attribution from Phu's feature/phu-phase2 contribution.
# Source: GinGerLicK3r/kubo-identify, commit 82601666d111b70e87805df7a5553cbe5b177708.
# Original file: src/qgeom/geometry/library_generator.py
# Original SHA-256: 8ce4444332f35994635973fe8ef198be95e8cb75997b8309074f7aa0df7b994e
# Port scope: attribution only; the submitted mathematical implementation is unchanged.
"""Rule-based candidate libraries: energy factor x tangent geometric block.

Implements the enumeration rules of the Phase 1 specification (see
docs/results/phu_phase1.md) for a target with a given free-index multiset and
total momentum-derivative count:

  R1 derivative count: g, Omega count 2; d g, d Omega, T count 3; d d g, d d Omega,
     d T, Lambda, Lambda_tilde and products of two order-2 blocks count 4;
     a velocity v^n_i counts 1, a band Hessian w^n_ij counts 2, Delta counts 0;
  R2 the free-index multiset equals the target's;
  R3 energy degree 0: divide by Delta^(number of v and w factors);
  R4 only Delta, v and w enter (no bare energies);
  R5 every column contains at least one geometric block.
Gamma and Im Q3 are excluded (fixed combinations of d g, d Omega and T); so are
normal-bundle objects. The generator never looks at labels or fitted results.
"""
from dataclasses import dataclass
import itertools
import numpy as np
from .hermitian_forms import hermitian_form, AXES
from .structures import StructuralChannel
from .projector_jets import projector_jets, energy_jets, multi_indices

BAND_NAMES = ('V', 'C')


@dataclass(frozen=True)
class Block:
    """One real tangent object: form name, tensor indices, extra momentum derivatives."""
    form: str
    indices: tuple
    derivative: tuple = ()

    @property
    def order(self):
        base = dict(g=2, Omega=2, T=3, Lambda=4, Lambda_tilde=4, ReQ5=5, ImQ5=5)[self.form]
        return base+len(self.derivative)

    @property
    def free(self):
        return tuple(sorted(self.indices+self.derivative))

    @property
    def name(self):
        prefix = ''.join(f'd{AXES[a]}' for a in self.derivative)
        letters = ''.join(AXES[a] for a in self.indices)
        if self.form in ('Lambda', 'Lambda_tilde', 'ReQ5', 'ImQ5'):
            letters = letters[0]+','+letters[1:]
        return (prefix+'_' if prefix else '')+f'{self.form}_{letters}'

    def evaluate(self, jets):
        return hermitian_form(self.form, jets, self.indices, self.derivative)


@dataclass(frozen=True)
class EnergyAtom:
    """v^band_i (one index) or w^band_ij (two indices) of a band energy."""
    band: int
    indices: tuple

    @property
    def name(self):
        return ('v' if len(self.indices) == 1 else 'w')+BAND_NAMES[self.band]+''.join(AXES[a] for a in self.indices)


@dataclass(frozen=True)
class Column:
    energy: tuple        # EnergyAtom factors (product), divided by Delta^len(energy)
    geometry: tuple      # Block factors (product)
    delta_power: int = 0  # extra Delta^r for the control library

    @property
    def name(self):
        power = -len(self.energy)+self.delta_power
        energy = '*'.join(a.name for a in self.energy) or ('1' if power < 0 else '')
        if power:
            energy += ('*D' if power == 1 else f'*D^{power}') if power > 0 else ('/D' if power == -1 else f'/D^{-power}')
        energy = energy.lstrip('*')
        geometry = '*'.join(b.name for b in self.geometry)
        return f'{energy} | {geometry}' if energy else geometry

    def geometry_channel(self):
        """The geometric factor as a StructuralChannel (reads context['projector_jets'][0])."""
        blocks = self.geometry

        def evaluate(band_state, config):
            jets = band_state.context['projector_jets'][0]
            return np.prod([b.evaluate(jets) for b in blocks], axis=0)
        signature = tuple(AXES[a] for b in blocks for a in b.derivative+b.indices)
        return StructuralChannel('*'.join(b.name for b in blocks), signature, sum(b.order for b in blocks), evaluate)

    def evaluate(self, context):
        """context: dict(projector_jets=..., energy_jets={0: ..., 1: ...}, gap=Delta)."""
        value = np.prod([b.evaluate(context['projector_jets']) for b in self.geometry], axis=0)
        for atom in self.energy:
            value = value*context['energy_jets'][atom.band][atom.indices]
        return value*context['gap']**(self.delta_power-len(self.energy))


def geometric_blocks(order, dimension=2):
    """All distinct real tangent blocks of a given derivative order (2D: Omega_xy only)."""
    pairs = list(itertools.combinations_with_replacement(range(dimension), 2))
    omega = [(0, 1)] if dimension == 2 else list(itertools.combinations(range(dimension), 2))
    sym = lambda r: list(itertools.combinations_with_replacement(range(dimension), r))
    if order == 2:
        return [(Block('g', p),) for p in pairs]+[(Block('Omega', o),) for o in omega]
    if order == 3:
        return ([(Block('g', p, (a,)),) for a in range(dimension) for p in pairs]
                +[(Block('Omega', o, (a,)),) for a in range(dimension) for o in omega]
                +[(Block('T', t),) for t in sym(3)])
    if order == 4:
        two = geometric_blocks(2, dimension)
        return ([(Block('g', p, d),) for d in sym(2) for p in pairs]
                +[(Block('Omega', o, d),) for d in sym(2) for o in omega]
                +[(Block('T', t, (a,)),) for a in range(dimension) for t in sym(3)]
                +[(Block(f, (a,)+s),) for f in ('Lambda', 'Lambda_tilde') for a in range(dimension) for s in sym(3)]
                +[x+y for x, y in itertools.combinations_with_replacement(two, 2)])
    raise ValueError('Blocks are defined for orders 2, 3, 4')


def energy_factors(count, dimension=2):
    """Unordered products of v (count 1) and w (count 2) atoms with total count."""
    atoms = ([EnergyAtom(n, (i,)) for n in range(2) for i in range(dimension)]
             +[EnergyAtom(n, p) for n in range(2) for p in itertools.combinations_with_replacement(range(dimension), 2)])
    weight = lambda a: len(a.indices)
    out = []
    for size in range(0, count+1):
        for combo in itertools.combinations_with_replacement(atoms, size):
            if sum(weight(a) for a in combo) == count:
                out.append(tuple(combo))
    return out


def generate_library(target, derivative_count=4, dimension=2, delta_powers=(0,)):
    """Columns obeying R1-R5 for the target free-index multiset (e.g. (0, 0, 0, 1))."""
    target = tuple(sorted(target))
    columns = []
    for energy_count in range(0, derivative_count-1):      # R5: geometry order >= 2
        for energy in energy_factors(energy_count, dimension):
            e_free = [a for atom in energy for a in atom.indices]
            for geometry in geometric_blocks(derivative_count-energy_count, dimension):
                g_free = [a for b in geometry for a in b.free]
                if tuple(sorted(e_free+g_free)) == target:
                    for r in delta_powers:
                        columns.append(Column(energy, geometry, r))
    return columns


def library_context(energies, vectors, jets, projector_order, energy_order=2, gap_tol=1e-10):
    """Exact projector jets of band 0 and energy jets of bands 0 and 1 at the same k."""
    p_idx = multi_indices(2, projector_order)
    e_idx = multi_indices(2, energy_order)
    return dict(projector_jets=projector_jets(energies, vectors, jets, 0, p_idx, gap_tol),
                energy_jets={n: energy_jets(energies, vectors, jets, n, e_idx, gap_tol) for n in (0, 1)},
                gap=energies[..., 1]-energies[..., 0])


def design_matrix(columns, context):
    return np.stack([np.asarray(c.evaluate(context), dtype=float) for c in columns], axis=-1)
