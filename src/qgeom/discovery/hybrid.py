"""Separate prescribed candidate factors from pure geometric channels.

The imported grammars provide explicit energy dependence. This bridge does not
fit constants or learn coefficient functions. It exposes the same representation
as X_l = G_{j(l)} E_l and C_j = sum_{l:j(l)=j} beta_l E_l. Free coefficient
learning instead uses G with independently supplied raw spectral coordinates;
E is a prescribed-library baseline, not a target or a required learner input.

For coefficient tomography, all energy coordinates AND energy derivatives on
which C depends must be fixed within each group of varied geometric probes.
The returned arrays alone do not establish rank, conditioning, or identifiability.
"""
from dataclasses import dataclass

import numpy as np

from qgeom.geometry.intraband_library import IntrabandColumn
from qgeom.geometry.library_generator import Column


def _real_finite(value, name):
    array = np.asarray(value)
    if np.iscomplexobj(array):
        raise ValueError(f'{name} must be real; imaginary values are not discarded')
    try:
        array = np.asarray(array, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f'{name} must be a numerical array') from exc
    if not np.isfinite(array).all():
        raise ValueError(f'{name} must be finite')
    return array


def _sample_array(value, batch_shape, name):
    array = _real_finite(value, name)
    if array.shape not in ((), batch_shape):
        raise ValueError(f'{name} shape {array.shape} does not match sample shape {batch_shape}')
    return np.broadcast_to(array, batch_shape)


@dataclass(frozen=True)
class SeparatedCandidateLibrary:
    """Real factor matrices with unchanged leading sample axes.

    geometry_matrix: (..., J); energy_matrix: (..., L);
    geometry_indices: (L,), assigning each prescribed column to one geometry.
    Geometry is deduplicated by the complete ordered Block tuple, never by
    observed values, and its first-occurrence order is preserved.
    """
    geometry_matrix: np.ndarray
    energy_matrix: np.ndarray
    geometry_indices: np.ndarray
    candidate_names: tuple
    geometry_names: tuple

    def reconstruct_features(self):
        """Recover the original prescribed feature matrix, without division."""
        with np.errstate(over='raise', invalid='raise'):
            try:
                features = self.geometry_matrix[..., self.geometry_indices] * self.energy_matrix
            except FloatingPointError as exc:
                raise ValueError('Nonfinite reconstructed candidate features') from exc
        return _real_finite(features, 'reconstructed candidate features')

    def coefficient_table(self, constants):
        """Map a real (L,) constant vector to prescribed coefficients (..., J).

        This is algebraic regrouping, not tomography or training. It satisfies
        sum_j G_j C_j = sum_l X_l beta_l at every sample. No division by G is used,
        so a zero geometric channel retains its well-defined energy coefficient.
        """
        beta = _real_finite(constants, 'constants')
        if beta.shape != (len(self.candidate_names),):
            raise ValueError('One constant per candidate column is required')
        coefficients = np.zeros(self.geometry_matrix.shape, dtype=float)
        with np.errstate(over='raise', invalid='raise'):
            try:
                for column, geometric in enumerate(self.geometry_indices):
                    coefficients[..., geometric] += self.energy_matrix[..., column] * beta[column]
            except FloatingPointError as exc:
                raise ValueError('Nonfinite prescribed coefficient table') from exc
        return _real_finite(coefficients, 'prescribed coefficient table')


def separate_candidate_library(columns, context):
    """Factor Column/IntrabandColumn objects using their native context maps.

    For Column use the map returned by library_context: projector_jets (an
    unbanded projector-jet map), energy_jets indexed by band, and gap. For
    IntrabandColumn use intraband_context: pj, epsC/epsV, and Delta jet maps.
    Mixed libraries require both conventions with identical projector jets.
    Every numerical scalar factor may be scalar or have exactly the projector
    batch shape; accidental broadcasting of different sample axes is rejected.
    All prescribed negative gap powers remain explicit and reject singular data.
    """
    columns = tuple(columns)
    if not columns:
        raise ValueError('A nonempty candidate library is required')
    if any(not isinstance(c, (Column, IntrabandColumn)) for c in columns):
        raise TypeError('Only Column and IntrabandColumn candidates are supported')
    names = tuple(c.name for c in columns)
    if len(set(names)) != len(names):
        raise ValueError('Candidate names must be unique')

    maps = []
    if any(isinstance(c, Column) for c in columns):
        maps.append(context['projector_jets'])
    if any(isinstance(c, IntrabandColumn) for c in columns):
        maps.append(context['pj'])
    pj = maps[0]
    for other in maps[1:]:
        if other is not pj and (set(other) != set(pj) or any(
                not np.array_equal(other[key], pj[key]) for key in pj)):
            raise ValueError('Mixed candidate libraries require identical projector jets')
    p = np.asarray(pj[()])
    if p.ndim < 2 or p.shape[-2] != p.shape[-1] or p.shape[-1] == 0:
        raise ValueError('Projectors must end in nonempty square matrix axes')
    if not np.isfinite(p).all():
        raise ValueError('Projectors must be finite')
    batch_shape = p.shape[:-2]
    if any(size == 0 for size in batch_shape):
        raise ValueError('Sample axes must be nonempty')

    geometry_keys, geometry_names, geometric_values = {}, [], []
    indices, energies = [], []
    for column in columns:
        key = tuple(column.geometry)
        if key not in geometry_keys:
            value = np.ones(batch_shape, dtype=float)
            with np.errstate(over='raise', invalid='raise'):
                try:
                    for block in key:
                        value = value * _sample_array(block.evaluate(pj), batch_shape, block.name)
                except FloatingPointError as exc:
                    raise ValueError('Nonfinite geometric product') from exc
            geometry_keys[key] = len(geometry_names)
            geometry_names.append('*'.join(block.name for block in key) or '1')
            geometric_values.append(_real_finite(value, 'geometric product'))
        indices.append(geometry_keys[key])

        energy = np.ones(batch_shape, dtype=float)
        with np.errstate(divide='raise', over='raise', invalid='raise'):
            try:
                if isinstance(column, Column):
                    for atom in column.energy:
                        energy = energy * _sample_array(
                            context['energy_jets'][atom.band][atom.indices], batch_shape, atom.name)
                    power = column.delta_power-len(column.energy)
                    gap = _sample_array(context['gap'], batch_shape, 'gap')
                else:
                    for factor in column.energy:
                        energy = energy * _sample_array(factor.evaluate(context), batch_shape, factor.name)
                    power = column.delta_power
                    gap = _sample_array(context['Delta'][()], batch_shape, 'Delta')
                if power:
                    energy = energy * gap**power
            except FloatingPointError as exc:
                raise ValueError('Singular or nonfinite prescribed energy factor') from exc
        energies.append(_real_finite(energy, 'prescribed energy factor'))

    result = SeparatedCandidateLibrary(
        geometry_matrix=np.stack(geometric_values, axis=-1),
        energy_matrix=np.stack(energies, axis=-1),
        geometry_indices=np.asarray(indices, dtype=int),
        candidate_names=names,
        geometry_names=tuple(geometry_names),
    )
    result.reconstruct_features()  # Reject finite factors whose product overflows.
    return result
