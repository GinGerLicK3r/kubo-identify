# Ported with attribution from Phu's feature/phu-phase2 contribution.
# Source: GinGerLicK3r/kubo-identify, commit 82601666d111b70e87805df7a5553cbe5b177708.
# Original file: src/qgeom/geometry/intraband_library.py
# Original SHA-256: c289b1b889407b9e8221b7065a670d393eb9a9be99e120a76d38462350016eb5
# Port scope: attribution only; the submitted mathematical implementation is unchanged.
"""Candidate libraries for the intraband correlator coefficients F^{(n)} (Phase 2, rules R1-R6).

Each column is (energy factor) x (energy factor) x (product of real tangent blocks), for a
target with free-index multiset {i, j, h_1, ..., h_n}:
  R1 derivative count n + 2 (energy factors count their derivatives, blocks their order);
  R2 free indices = the target's multiset;
  R3 exactly two energy factors from {d^m eps^C : m >= 1} and {d^m Delta : m >= 0}, no division;
     m <= 5, because each vertex d_iH[k + q/2] expanded to fourth order in q carries at most
     d^5 eps^C, d^5 Delta or d^4 Delta (two-band H = eps^C 1 - Delta P);
  R4 bare eps^C never appears;
  R5 only the blocks below (no Gamma, no Im[Q_{a,ij}], no normal-frame objects);
  R6 control library: every column times Delta^r.
Blocks by order: 2: g, Omega_xy; 3: d g, d Omega, T; 4: d d g, d d Omega, d T, Lambda,
Lambda_tilde; 5: d^3 g, d^3 Omega, d d T, d Lambda, d Lambda_tilde, ReQ5, ImQ5; 6: one more
derivative of each; plus products of blocks whose orders add up (no order-1 block exists).
The generator never looks at labels or fitted results.
"""
from collections import defaultdict
from dataclasses import dataclass
import itertools
import numpy as np
from .hermitian_forms import AXES
from .library_generator import Block
from .projector_jets import projector_jets, energy_jets, multi_indices

MAX_ENERGY_ORDER = 5
BASE = dict(g=2, Omega=2, T=3, Lambda=4, Lambda_tilde=4, ReQ5=5, ImQ5=5)


@dataclass(frozen=True)
class EnergyFactor:
    """d^indices eps^C ('epsC') or d^indices eps^V ('epsV'), at least one index, or d^indices Delta ('Delta')."""
    kind: str
    indices: tuple

    @property
    def name(self):
        prefix = ''.join(f'd{AXES[a]}' for a in self.indices)
        return (prefix+'_' if prefix else '')+self.kind

    def evaluate(self, context):
        return context[self.kind][self.indices]


@dataclass(frozen=True)
class IntrabandColumn:
    energy: tuple          # two EnergyFactor, sorted
    geometry: tuple        # Block factors; () is the block "1"
    delta_power: int = 0

    @property
    def name(self):
        energy = '*'.join(e.name for e in self.energy)
        if self.delta_power:
            energy += f'*Delta^{self.delta_power}'
        return f"{energy} | {'*'.join(b.name for b in self.geometry) or '1'}"

    @property
    def order(self):
        return sum(len(e.indices) for e in self.energy)+sum(b.order for b in self.geometry)

    def evaluate(self, context):
        value = self.energy[0].evaluate(context)*self.energy[1].evaluate(context)
        for block in self.geometry:
            value = value*block_value(block, context)
        return value*context['Delta'][()]**self.delta_power if self.delta_power else value


def block_value(block, context):
    cache = context.setdefault('cache', {})
    if block not in cache:
        cache[block] = np.asarray(block.evaluate(context['pj']), dtype=float)
    return cache[block]


def single_blocks(order, dimension=2):
    sym = lambda r: list(itertools.combinations_with_replacement(range(dimension), r))
    out = []
    for form, base in BASE.items():
        extra = order-base
        if extra < 0:
            continue
        if form == 'g':
            index_sets = sym(2)
        elif form == 'Omega':
            index_sets = [(0, 1)]
        elif form == 'T':
            index_sets = sym(3)
        else:                                    # Lambda, Lambda_tilde: (a, ijk); ReQ5, ImQ5: (a, ijkl)
            index_sets = [(a,)+s for a in range(dimension) for s in sym(base-1)]
        out += [Block(form, idx, d) for d in sym(extra) for idx in index_sets]
    return out


def geometric_products(order, dimension=2):
    """Blocks and products of blocks with total order `order` (order 0: the empty product)."""
    if order == 0:
        return [()]
    singles = [(o, b) for o in range(2, order+1) for b in single_blocks(o, dimension)]
    out = []
    for size in range(1, order//2+1):
        for combo in itertools.combinations_with_replacement(range(len(singles)), size):
            if sum(singles[c][0] for c in combo) == order:
                out.append(tuple(singles[c][1] for c in combo))
    return out


def energy_factors(dimension=2, max_order=MAX_ENERGY_ORDER, band_energy='epsC'):
    """Energy factors; band_energy 'epsC' (default) or 'epsV' spans the same space (eps^C = eps^V + Delta)."""
    if band_energy not in ('epsC', 'epsV'):
        raise ValueError('band_energy must be epsC or epsV')
    out = []
    for m in range(0, max_order+1):
        for idx in itertools.combinations_with_replacement(range(dimension), m):
            if m:
                out.append(EnergyFactor(band_energy, idx))
            out.append(EnergyFactor('Delta', idx))
    return out


def generate_intraband_library(target, delta_powers=(0,), dimension=2, band_energy='epsC'):
    """Columns obeying R1-R6 for the free-index multiset `target` (length n + 2).

    band_energy='epsV' builds the same span in the (eps^V, Delta) basis instead of (eps^C, Delta).
    """
    target = tuple(sorted(target))
    total = len(target)
    by_order = {}
    for order in [0]+list(range(2, total+1)):
        groups = defaultdict(list)
        for g in geometric_products(order, dimension):
            groups[tuple(sorted(a for b in g for a in b.free))].append(g)
        by_order[order] = groups
    columns = []
    for e1, e2 in itertools.combinations_with_replacement(energy_factors(dimension, band_energy=band_energy), 2):
        used = len(e1.indices)+len(e2.indices)
        rest = total-used
        if rest < 0 or rest == 1:
            continue
        remaining = list(target)
        try:
            for a in e1.indices+e2.indices:
                remaining.remove(a)
        except ValueError:
            continue
        for g in by_order[rest].get(tuple(sorted(remaining)), []):
            for r in delta_powers:
                columns.append(IntrabandColumn((e1, e2), g, r))
    return columns


def intraband_context(energies, vectors, jets, projector_order=5, energy_order=MAX_ENERGY_ORDER, dimension=2, gap_tol=1e-10):
    """Exact projector jets of the occupied band and d^m eps^C, d^m Delta (two bands: band 0 = V)."""
    pj = projector_jets(energies, vectors, jets, 0, multi_indices(dimension, projector_order), gap_tol)
    idx = multi_indices(dimension, energy_order)
    eps_v = energy_jets(energies, vectors, jets, 0, idx, gap_tol)
    eps_c = energy_jets(energies, vectors, jets, 1, idx, gap_tol)
    return dict(pj=pj, epsC=eps_c, epsV=eps_v, Delta={k: eps_c[k]-eps_v[k] for k in eps_c}, cache={})


def design_matrix(columns, context):
    return np.stack([np.asarray(c.evaluate(context), dtype=float) for c in columns], axis=-1)
