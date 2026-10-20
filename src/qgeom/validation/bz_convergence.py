"""Generic scalar periodic-quadrature diagnostics; no response physics."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class SquareMesh:
    n: int
    shift: tuple = (0., 0.)

    def __post_init__(self):
        if isinstance(self.n, bool) or not isinstance(self.n, (int, np.integer)) or self.n < 2:
            raise ValueError('Mesh size must be an integer >= 2')
        if len(self.shift) != 2 or not np.isfinite(self.shift).all() or any(s < 0 or s >= 1 for s in self.shift):
            raise ValueError('Two finite fractional-cell shifts in [0,1) required')

    def points(self):
        axes = [-np.pi + 2*np.pi*(np.arange(self.n, dtype=np.float64)+s)/self.n for s in self.shift]
        return np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1)


def summarize_scalar(values, mesh):
    """Float64 statistics with signed contributions normalized by all N**2 points."""
    values = np.asarray(values)
    if not isinstance(mesh, SquareMesh) or values.shape != (mesh.n, mesh.n) or values.dtype.kind not in 'fiu':
        raise ValueError('Real scalar array must match the declared square mesh')
    a = np.asarray(values, dtype=np.float64, order='C')
    if not np.isfinite(a).all():
        raise ValueError('Nonfinite integrand; preserve samples and fail the numerical check')
    mean = float(a.mean(dtype=np.float64))
    return dict(N=int(mesh.n), shift_x=float(mesh.shift[0]), shift_y=float(mesh.shift[1]),
                mean=mean, rms=float(np.sqrt(np.mean(a*a, dtype=np.float64))),
                minimum=float(a.min()), maximum=float(a.max()), max_absolute=float(np.max(np.abs(a))),
                finite_fraction=1., nonfinite_count=0,
                positive_contribution=float(np.maximum(a, 0).mean(dtype=np.float64)),
                negative_contribution=float(np.minimum(a, 0).mean(dtype=np.float64)),
                mean_absolute=float(np.abs(a).mean(dtype=np.float64)),
                cancellation_index=float(np.abs(a).mean(dtype=np.float64))/max(abs(mean), 1e-15))


@dataclass(frozen=True)
class ConvergenceRule:
    relative_mean: float = .01
    relative_rms: float = .001
    absolute_floor: float = 1e-10
    signal_multiple: float = 5.

    def __post_init__(self):
        if not np.isfinite(list(vars(self).values())).all() or any(v <= 0 for v in vars(self).values()):
            raise ValueError('Convergence tolerances must be finite and positive')


def classify_sequence(unshifted, shifted, rule=ConvergenceRule(), expected=(32,48,64,96,128)):
    """Classify summaries, keeping quadrature agreement separate from signal size.

    unshifted maps N to {mean,rms}. shifted is the separate N96 half-cell
    summary. Missing planned grids are inconclusive; no extrapolation is used.
    """
    missing = [int(n) for n in expected if n not in unshifted]
    if shifted is None:
        missing.append('N96_shift')
    for row in list(unshifted.values()) + ([] if shifted is None else [shifted]):
        if not np.isfinite([row['mean'],row['rms']]).all() or row['rms'] < 0:
            raise ValueError('Invalid finite scalar summary')
    sequence = [{'N':int(n),'mean':float(row['mean']),'rms':float(row['rms'])}
                for n,row in sorted(unshifted.items())]
    if missing:
        return dict(classification='INCONCLUSIVE_GRID', complete=False, missing=missing,
                    numerical_gates_passed=False, resolved_nonzero=False, sequence=sequence)
    i = {n:float(unshifted[n]['mean']) for n in expected}
    rms = float(unshifted[128]['rms'])
    eps = max(rule.relative_mean*abs(i[128]), rule.relative_rms*rms, rule.absolute_floor)
    drift, alias = abs(i[128]-i[96]), abs(float(shifted['mean'])-i[96])
    numerical = drift <= eps and alias <= eps
    resolved = abs(i[128]) > rule.signal_multiple*eps
    stable = bool(np.sign(i[64]) == np.sign(i[96]) == np.sign(i[128]))
    classification = ('INCONCLUSIVE_GRID' if not numerical or (resolved and not stable) else
                      'CONVERGED_RESOLVED_SIGNAL' if resolved else 'CONVERGED_CANCELLATION_DOMINATED')
    differences = [abs(i[b]-i[a]) for a,b in zip(expected[:-1],expected[1:])]
    ratios = [b/a if a != 0 else None for a,b in zip(differences[:-1],differences[1:])]
    return dict(classification=classification, complete=True, missing=[], sequence=sequence,
                I64=i[64], I96=i[96], I96_shift=float(shifted['mean']), I128=i[128], R128=rms,
                epsilon=eps, drift_128_96=drift, shift_drift=alias,
                drift_96_64=abs(i[96]-i[64]), drift_64_48=abs(i[64]-i[48]),
                adjacent_absolute_changes=differences, change_ratios=ratios,
                unshifted_passed=bool(drift<=eps), shifted_passed=bool(alias<=eps),
                numerical_gates_passed=bool(numerical), resolved_nonzero=bool(resolved),
                signal_interpretation='RESOLVED_NONZERO' if resolved else 'CANCELLATION_DOMINATED',
                sign_stable=stable, earlier_sign_disagreement=bool(any(np.sign(i[n])!=np.sign(i[128]) for n in (32,48))))


def checkpoint_status(cases):
    """Require every case to pass and at least one resolved nonzero integral."""
    if not cases or any(c['classification']=='INCONCLUSIVE_GRID' for c in cases):
        return 'INCONCLUSIVE_GRID'
    if any(c['classification']=='FAILED_PHYSICS_CHECK' for c in cases):
        return 'FAILED'
    if any(c['classification']=='CONVERGED_RESOLVED_SIGNAL' for c in cases):
        return 'READY_FOR_REVIEW'
    return 'INCONCLUSIVE_INTEGRATED_SIGNAL'
