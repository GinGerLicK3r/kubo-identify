"""Does the Delta^r control library rediscover the homogeneous powers? (development data only)

python control_analysis.py   (after fit.py; writes results/control_analysis.json)

Reads the full-OLS solution of the 108-column control fit (results/fit_control.json)
and reports the scaled weight |beta_j| s_j of every column, grouped by Delta power r.
"""
import numpy as np
from qgeom.geometry.library_generator import generate_library
from data import HERE, read, write

control = {c.name: c for c in generate_library((0, 0, 0, 1), delta_powers=(-1, 0, 1))}
fit = read(HERE/'results'/'fit_control.json')
names, scales = fit['column_names'], np.asarray(fit['scales'])
beta = np.asarray(fit['full_ols']['beta'])
weight = np.abs(beta)*scales/np.max(np.abs(beta)*scales)
power = np.array([control[n].delta_power for n in names])
ranked = sorted(zip(weight, names, beta, power), reverse=True)
out = dict(max_scaled_weight_by_power={str(r): float(weight[power == r].max()) for r in (-1, 0, 1)},
           columns_above_1e_8=[dict(name=n, delta_power=int(r), beta=repr(float(b)), scaled_weight=float(w))
                               for w, n, b, r in ranked if w > 1e-8],
           validation_errors={k: v['relative_l2'] for k, v in fit['full_ols']['validation_errors'].items()})
write(HERE/'results'/'control_analysis.json', out)
print(out['max_scaled_weight_by_power'])
for row in out['columns_above_1e_8']:
    print(f"{row['scaled_weight']:.1e} r={row['delta_power']:+d} {row['name']} {row['beta']}")
