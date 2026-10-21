"""Q1 sparse baseline with exact geometry: shared model, geometry and feature code.

Exploratory study in the user's lane (not a ticket). The Hamiltonian family,
labels, 12-term library and fitting are the collaborator's, called unchanged;
only the geometric feature columns change. See README.md.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
from qgeom.core.two_band import matrix
from qgeom.core.derivatives import difference
from qgeom.core.domain import periodic_grid
from qgeom.geometry.projector_jets import projector_jets
from qgeom.geometry.periodic_fft import periodic_projector_jets
from qgeom.geometry.hermitian_forms import hermitian_form
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel
import qgeom.benchmarks.q1_two_band.q1_geometry as fd_geometry

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
KEYS = ('s', 'tx', 'ty', 'u', 'v', 'm', 'zx', 'zy', 'zm', 'a', 'b', 'c')
FEATURE_INDICES = [(0,), (1,), (0, 0), (0, 1)]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path, data):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(data, indent=1)+'\n', encoding='utf-8')


def jets(x, y, p):
    """H and its analytic derivatives to second order for the S2 family (docs/PHYSICS.md).

    Same formula as q1_discovery_model.matrices, which accepts only H1-H6;
    this copy is checked against it on H1-H6 before any fit.
    """
    s, tx, ty, u, v, m, zx, zy, zm, a, b, c = (p[k] for k in KEYS)
    sx, sy, sp, sm = np.sin(x), np.sin(y), np.sin(x+y), np.sin(x-y)
    cx, cy, cp, cm = np.cos(x), np.cos(y), np.cos(x+y), np.cos(x-y)
    return {(): matrix(a*sx+b*sy+c*sp, s*(tx*sx+u*sp), s*(ty*sy+v*sm), s*(m+zx*cx+zy*cy+zm*cp)),
            (0,): matrix(a*cx+c*cp, s*(tx*cx+u*cp), s*v*cm, s*(-zx*sx-zm*sp)),
            (1,): matrix(b*cy+c*cp, s*u*cp, s*(ty*cy-v*cm), s*(-zy*sy-zm*sp)),
            (0, 0): matrix(-a*sx-c*sp, s*(-tx*sx-u*sp), -s*v*sm, s*(-zx*cx-zm*cp)),
            (0, 1): matrix(-c*sp, -s*u*sp, s*v*sm, -s*zm*cp),
            (1, 1): matrix(-b*sy-c*sp, -s*u*sp, s*(-ty*sy-v*sm), s*(-zy*cy-zm*cp))}


def solve(p, n):
    """Eigensystem, labels and spectral coordinates on the N x N grid."""
    x, y = periodic_grid(n)
    h = jets(x, y, p)
    e, u = np.linalg.eigh(h[()])
    base = dict(H=h[()], Jx=h[(0,)], Jy=h[(1,)], Hxx=h[(0, 0)], Hxy=h[(0, 1)], energies=e, vectors=u)
    label = kernel.direct_derivative(base)['Y_K']          # collaborator's Kubo label, unchanged
    sums = kernel.spectral_sums(base)
    return dict(x=x, y=y, jets=h, energies=e, vectors=u, label=label, gap=e[..., 1]-e[..., 0],
                Sx=sums['Sx'].real, Sy=sums['Sy'].real, Sx_imag=float(np.max(np.abs(sums['Sx'].imag))),
                Sy_imag=float(np.max(np.abs(sums['Sy'].imag))))


def geometry(solved, method, n):
    """g_xx, g_xy, d_x g_xy, d_y g_xx (and Omega_xy) of the valence band."""
    if method == 'fd':
        # Collaborator's centered finite differences, as in T005 (reproduction only).
        g = fd_geometry.evaluate(solved['vectors'], 2*np.pi/n)
        return dict(gxx=g['gxx'].real, gxy=g['gxy'].real, dgxy=g['dgxy'].real,
                    dygxx=difference(g['gxx'], 2*np.pi/n, 1).real, Omega=g['Omega'].real)
    if method == 'exact':
        pj = projector_jets(solved['energies'], solved['vectors'], solved['jets'], 0, FEATURE_INDICES)
    elif method == 'fft':
        u = solved['vectors'][..., :, 0]
        pj = periodic_projector_jets(u[..., :, None]*u.conj()[..., None, :], FEATURE_INDICES)
    else:
        raise ValueError(method)
    return dict(gxx=hermitian_form('g', pj, 'xx'), gxy=hermitian_form('g', pj, 'xy'),
                dgxy=hermitian_form('g', pj, 'xy', 'x'), dygxx=hermitian_form('g', pj, 'xx', 'y'),
                Omega=hermitian_form('Omega', pj, 'xy'))


def features(g, gap, sx, sy):
    """The T005 12-column library: block-major (Mx, My, Dx, Dy), weight-minor (1/gap, 1, gap), E0=1."""
    blocks = (sx*g['gxy'], sy*g['gxx'], g['dgxy'], g['dygxx'])
    return np.stack([v*w for v in blocks for w in (1/gap, np.ones_like(gap), gap)], axis=-1)


def chern_number(omega, n):
    """(1/2 pi) sum Omega_xy dk^2 on the periodic grid."""
    return float(np.sum(omega)*(2*np.pi/n)**2/(2*np.pi))


def spectrum_summary(solved, omega, n):
    e = solved['energies']
    return dict(min_gap=float(solved['gap'].min()), chern=chern_number(omega, n),
                valence_max=float(e[..., 0].max()), conduction_min=float(e[..., 1].min()),
                insulating_at_mu0=bool(e[..., 0].max() < 0 < e[..., 1].min()))


def relative_l2(prediction, label):
    return float(np.linalg.norm(prediction-label)/np.linalg.norm(label))
