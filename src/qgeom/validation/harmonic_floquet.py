"""Independent finite-field optical harmonics from sampled Bloch matrices.

This reference samples H(k+A(t)e_x) and J(k+A(t)e_x) directly; it imports no
Hamiltonian jets, perturbative responses, geometry, or learned coefficients.
The caller supplies J=-dH/dk_x and A(t)=2*a*cos(omega*t). We use
u(t)=sum_m u_m exp(-im*omega*t), H_p=mean_t H(t) exp(+ip*omega*t), and the
Sambe matrix H_{m-l}-m*omega*delta_{ml}. The reported current coefficient is
j_n=mean_t <u(t)|J(t)|u(t)> exp(+in*omega*t), without amplitude normalization.

Preparation is the clean adiabatic continuation of ONE initially occupied,
isolated lowest band (the two-band pilot has one occupied band). This does not
implement a Fermi distribution, disorder, relaxation, or resonant occupations.
The sign convention agrees with qgeom.validation.floquet_reference, but this
direct-sampling implementation is new and does not reuse its finite-sample
perturbation or matrix-building code. Cutoff/time-grid convergence remains an
external check; diagnostics must not be replaced by timewise renormalization.
"""
import numpy as np


def _real_scalar(value, name, positive=False):
    array = np.asarray(value)
    if array.shape != () or np.iscomplexobj(array):
        raise ValueError(f'{name} must be a real scalar')
    try:
        result = float(array)
    except (TypeError, ValueError) as exc:
        raise ValueError(f'{name} must be a real scalar') from exc
    if not np.isfinite(result) or (positive and result <= 0):
        raise ValueError(f'{name} must be finite' + (' and positive' if positive else ''))
    return result


def _matrix(value, batch_shape, name, bands=None):
    matrix = np.asarray(value, dtype=complex)
    if matrix.ndim < 2 or matrix.shape[-2] != matrix.shape[-1] or matrix.shape[-1] < 2:
        raise ValueError(f'{name} must end in square matrix axes of size at least two')
    if bands is not None and matrix.shape[-1] != bands:
        raise ValueError(f'{name} changed band count')
    try:
        matrix = np.broadcast_to(matrix, batch_shape + matrix.shape[-2:])
    except ValueError as exc:
        raise ValueError(f'{name} does not match momentum sample axes') from exc
    if not np.isfinite(matrix).all():
        raise ValueError(f'{name} must be finite')
    defect = np.linalg.norm(matrix-matrix.swapaxes(-1, -2).conj(), axis=(-2, -1))
    scale = np.maximum(1., np.linalg.norm(matrix, axis=(-2, -1)))
    if np.any(defect > 1e-11*scale):
        raise ValueError(f'{name} must be Hermitian')
    return matrix


def finite_field_harmonics(hamiltonian, current, k, frequency, amplitude,
                          cutoff=7, time_samples=128, harmonics=(1, 3, 5)):
    """Track one occupied Floquet band and return its finite-field current.

    Both callbacks receive shifted momenta with exactly the input k shape.
    Their outputs must be Hermitian (..., bands, bands), with the same leading
    sample axes (a constant matrix may broadcast). k has shape (..., dimension).
    Results preserve the leading sample axes; no momentum integration is done.

    Tracking requires central overlap >0.95 and a positive margin to every
    competing eigenvector at every k. On failure, harmonics is None while all
    tracking/truncation diagnostics are retained. No response is thereby
    accepted. Successful tracking alone does not establish convergence.

    minimum time_samples = 4*cutoff+1 resolves H_p for every retained sideband
    difference |p|<=2*cutoff without discrete-grid collisions. This lower bound
    is not a claim of Fourier-tail or current-harmonic convergence.
    """
    frequency = _real_scalar(frequency, 'frequency', positive=True)
    amplitude = _real_scalar(amplitude, 'amplitude')
    if isinstance(cutoff, (bool, np.bool_)) or not isinstance(cutoff, (int, np.integer)) or cutoff < 1:
        raise ValueError('cutoff must be a positive integer')
    if isinstance(time_samples, (bool, np.bool_)) or not isinstance(time_samples, (int, np.integer)):
        raise ValueError('time_samples must be an integer')
    harmonics = tuple(harmonics)
    if not harmonics or len(set(harmonics)) != len(harmonics) or any(
            isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 0
            for n in harmonics):
        raise ValueError('harmonics must be distinct nonnegative integers')
    if cutoff < max(harmonics):
        raise ValueError('cutoff must be at least the largest requested harmonic')
    minimum_samples = 4*cutoff+1
    if time_samples < minimum_samples:
        raise ValueError(f'time_samples must be at least {minimum_samples}')
    momentum = np.asarray(k)
    if np.iscomplexobj(momentum):
        raise ValueError('Momenta must be real')
    momentum = np.asarray(momentum, dtype=float)
    if momentum.ndim < 1 or momentum.shape[-1] == 0 or any(size == 0 for size in momentum.shape):
        raise ValueError('k must have nonempty momentum and sample axes')
    if not np.isfinite(momentum).all():
        raise ValueError('Momenta must be finite')
    if not callable(hamiltonian) or not callable(current):
        raise TypeError('hamiltonian and current must be callable')
    batch_shape = momentum.shape[:-1]
    h0 = _matrix(hamiltonian(momentum.copy()), batch_shape, 'unperturbed Hamiltonian')
    bands = h0.shape[-1]
    initial_energies, initial_vectors = np.linalg.eigh(h0)
    initial_gap = initial_energies[..., 1]-initial_energies[..., 0]
    if np.any(initial_gap <= 1e-10*np.maximum(1., np.linalg.norm(h0, axis=(-2, -1)))):
        raise ValueError('The initially occupied lowest band must be isolated')

    theta = 2*np.pi*np.arange(time_samples)/time_samples
    h_samples, j_samples = [], []
    for angle in theta:
        shifted = momentum.copy()
        shifted[..., 0] += 2*amplitude*np.cos(angle)
        h_samples.append(_matrix(hamiltonian(shifted.copy()), batch_shape, 'sampled Hamiltonian', bands).copy())
        j_samples.append(_matrix(current(shifted.copy()), batch_shape, 'sampled current', bands).copy())
    h_samples, j_samples = np.stack(h_samples), np.stack(j_samples)

    sidebands = np.arange(-cutoff, cutoff+1)
    fourier_orders = np.arange(-2*cutoff, 2*cutoff+1)
    positive_phases = np.exp(1j*theta[:, None]*fourier_orders[None, :])
    h_fourier = np.einsum('tp,t...ij->p...ij', positive_phases/time_samples, h_samples)
    dimension = len(sidebands)*bands
    sambe = np.empty(batch_shape+(dimension, dimension), dtype=complex)
    for row, m in enumerate(sidebands):
        rows = slice(row*bands, (row+1)*bands)
        for column, ell in enumerate(sidebands):
            columns = slice(column*bands, (column+1)*bands)
            sambe[..., rows, columns] = h_fourier[m-ell+2*cutoff]
            if row == column:
                sambe[..., rows, columns] -= m*frequency*np.eye(bands)
    hermiticity = np.linalg.norm(sambe-sambe.swapaxes(-1, -2).conj(), axis=(-2, -1))
    sambe_scale = np.maximum(1., np.linalg.norm(sambe, axis=(-2, -1)))
    if not np.isfinite(sambe).all() or np.any(hermiticity > 1e-11*sambe_scale):
        raise ValueError('Sampled Sambe matrix is nonfinite or non-Hermitian')
    quasienergies, vectors = np.linalg.eigh(sambe)
    central = vectors[..., cutoff*bands:(cutoff+1)*bands, :]
    ground = initial_vectors[..., :, 0]
    weights = np.abs(np.einsum('...i,...ij->...j', ground.conj(), central))**2
    selected = np.argmax(weights, axis=-1)
    overlap = np.take_along_axis(weights, selected[..., None], axis=-1)[..., 0]
    second = np.partition(weights, -2, axis=-1)[..., -2]
    margin = overlap-second
    occupied = np.take_along_axis(vectors, selected[..., None, None], axis=-1)[..., 0]
    selected_energy = np.take_along_axis(quasienergies, selected[..., None], axis=-1)[..., 0]
    tracking_pass = bool(np.all((overlap > .95) & (margin > 0.)))

    residual = np.linalg.norm(
        np.einsum('...ij,...j->...i', sambe, occupied)-selected_energy[..., None]*occupied, axis=-1)
    residual /= np.maximum(1., np.linalg.norm(sambe, axis=(-2, -1))+np.abs(selected_energy))
    blocks = occupied.reshape(batch_shape+(len(sidebands), bands))
    edge_weight = np.sum(np.abs(blocks[..., 0, :])**2+np.abs(blocks[..., -1, :])**2, axis=-1)
    negative_phases = np.exp(-1j*theta[:, None]*sidebands[None, :])
    periodic_state = np.einsum('tm,...mi->t...i', negative_phases, blocks)
    time_norm = np.sum(np.abs(periodic_state)**2, axis=-1)
    norm_error = np.max(np.abs(time_norm-1.), axis=0)
    # Deliberately do not divide the state or current by its time-dependent norm.
    expectation = np.einsum('t...i,t...ij,t...j->t...', periodic_state.conj(), j_samples, periodic_state)
    current_imaginary_error = np.max(np.abs(expectation.imag), axis=0)
    measured = {int(n): np.einsum('t,t...->...', np.exp(1j*n*theta)/time_samples, expectation)
                for n in harmonics} if tracking_pass else None
    if measured is not None and batch_shape == ():
        measured = {n: complex(value) for n, value in measured.items()}
    return dict(
        harmonics=measured,
        tracking_pass=tracking_pass,
        occupied_overlap=float(np.min(overlap)),
        assignment_margin=float(np.min(margin)),
        eigen_residual=float(np.max(residual)),
        sideband_edge_weight=float(np.max(edge_weight)),
        norm_error=float(np.max(norm_error)),
        sambe_hermiticity_error=float(np.max(hermiticity/sambe_scale)),
        current_imaginary_error=float(np.max(current_imaginary_error)),
        tracking=dict(overlap=overlap, margin=margin, selected_index=selected,
                      selected_quasienergy=selected_energy, initial_gap=initial_gap),
        per_point=dict(eigen_residual=residual, sideband_edge_weight=edge_weight,
                       norm_error=norm_error, current_imaginary_error=current_imaginary_error),
        configuration=dict(frequency=frequency, amplitude=amplitude, cutoff=int(cutoff),
                           time_samples=int(time_samples), harmonics=[int(n) for n in harmonics],
                           occupied_bands=1, drive='A(theta)=2*a*cos(theta)',
                           fourier_convention='exp(-in*theta); coefficients use exp(+in*theta)'),
    )
