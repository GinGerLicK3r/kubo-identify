"""Fit a shared affine denominator continuously from raw five-band energies.

Variable projection eliminates linear numerators. A linearized rational fit
initializes nonlinear response least squares. Geometry and tensor slots are supplied.
"""
import json
from itertools import permutations
import numpy as np
from scipy.optimize import least_squares
import run_q2_named_energy_search as prior
from run_q2_named_full import OUT

original_spectra = prior.spectra
original_pjets = prior.pjets
prior.spectra = lambda n, seed: original_spectra(n, seed + 910000)
prior.pjets = lambda n, seed: original_pjets(n, seed + 910000)
denominator = None


def raw(e):
    return np.column_stack((np.ones(e.shape[1]), e.T))


def fit_denominator():
    e = prior.spectra(90, 510001)
    p = prior.pjets(14, 510002)
    x = raw(e)
    y = prior.target(p, e, {}).T
    # Coefficient of E_gamma is fixed to one solely to remove scale ambiguity.
    free = [0, 1, 3, 4, 5]
    q = np.linalg.qr(x, mode='reduced')[0]
    product = y[:, :, None] * x[:, None, :]
    projected = product - np.einsum('ni,ijc->njc', q, np.einsum('ni,njc->ijc', q, product))
    z = projected.reshape(-1, 6)
    initial = np.linalg.lstsq(z[:, free], -z[:, 2], rcond=None)[0]

    def vector(parameters):
        d = np.zeros(6)
        d[2] = 1
        d[free] = parameters
        return d

    def residual(parameters):
        design = x / (x @ vector(parameters))[:, None]
        numerator = np.linalg.lstsq(design, y, rcond=None)[0]
        return ((design @ numerator - y) / np.linalg.norm(y)).ravel()

    fitted = least_squares(residual, initial, max_nfev=80, gtol=1e-13, ftol=1e-13, xtol=1e-13)
    d = vector(fitted.x)
    design = x / (x @ d)[:, None]
    a = np.linalg.lstsq(design, y, rcond=None)[0]
    (OUT / 'rational_parameters.json').write_text(json.dumps(dict(
        coordinates=['1','E_nu','E_gamma','E_2','E_3','E_4'],
        denominator=d.tolist(), numerator_by_geometry=a.T.tolist(),
        initialization=vector(initial).tolist(), optimizer_success=bool(fitted.success),
        training_relative=float(np.linalg.norm(residual(fitted.x))),
        denominator_assumption='One shared affine denominator, coefficient of E_gamma fixed to 1'), indent=2))
    return d


def candidates(e):
    # Coordinate change AFTER fitting the raw numerator and denominator. This is
    # the catalog's unique organization of the fitted affine numerator.
    num = np.vstack((np.ones(e.shape[1]), e[0], e[1:] - e[0])).T
    return {'learned_affine': num / (raw(e) @ denominator)[:, None]}


def main():
    global denominator
    denominator = fit_denominator()
    prior.candidates = candidates
    prior.main()
    comparison = json.loads((OUT / 'comparison.json').read_text())
    expected = np.array([0., -1., 1., 0., 0., 0.])
    comparison['denominator_max_coefficient_error'] = float(np.max(abs(denominator - expected)))
    comparison['full_spectral_match'] = bool(np.max(abs(denominator - expected)) < 1e-9)
    (OUT / 'comparison.json').write_text(json.dumps(comparison, indent=2))
    # Full named tensor on fresh geometries, all pairs and components.
    from run_q2_full_discovery import random_context, literal_labels
    from q2_reference_compare import reference_y
    ctx = random_context(5, 3, 9815541)
    terms = json.loads((OUT / 'frozen.json').read_text())['terms']
    pairs, axes, pred = reference_y(ctx, pairs=list(permutations(range(5), 2)), named_coefficients=terms)
    # The named evaluator uses canonical gaps. Check the learned denominator
    # before rational simplification explicitly, for each ordered band pair.
    for index, (nu, ga) in enumerate(pairs):
        order = [nu, ga] + [b for b in range(5) if b not in (nu, ga)]
        energies = ctx['energies'][:, order].T
        pred[index] *= (energies[1] - energies[0]) / (raw(energies) @ denominator)
    labels = literal_labels(ctx)
    truth = np.array([[labels[:,a,b,i,j,h,k] for i,j,h,k in axes] for a,b in pairs])
    scores = dict(values=int(truth.size), relative=float(np.linalg.norm(pred-truth)/np.linalg.norm(truth)),
                  max_abs=float(np.max(abs(pred-truth))), seed=9815541,
                  denominator='unrounded fitted values', numerator='rationalized geometric coefficients')
    (OUT / 'heldout.json').write_text(json.dumps(scores, indent=2))
    print('RATIONAL', denominator, comparison, scores)


if __name__ == '__main__':
    main()
