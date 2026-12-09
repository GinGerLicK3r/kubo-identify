"""Exact, bounded anchor elimination for the saved nonlinear mixed-q chart.

No execution at import. ``run(out)`` is called only by an accounted driver.
This is a symbolic representation change, not new Kubo labels or a complete
minimal geometric basis. Covariant derivative order is never changed.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'docs/dc_qpair_chart/q1_q2_reduced.csv'


def _edge(a, b, axis='u', derivative=''):
    return (str(a), str(b), derivative, axis)


def _clean(c):
    return Counter({k: v for k, v in c.items() if v})


def _signature(c):
    return tuple(sorted((k, v) for k, v in c.items() if v))


def _expand_source(text):
    """Formal commuting scalar matrix elements, with ordered derivatives."""
    c = Counter()
    for token in filter(None, text.split('*')):
        a, b = token[1:3]
        if token.startswith('g'):
            c[_edge(a, b)] += 1
            c[_edge(b, a)] += 1
        elif token.startswith('J'):
            d = token[3]
            for x, y in ((a, b), (b, d), (d, a)):
                c[_edge(x, y)] += 1
        elif token.startswith('R'):
            word = token.split(':', 1)[1]
            derivative = word.split(' ', 1)[0][2:] if word.startswith('D_') else ''
            c[_edge(a, b, word[-1], derivative)] += 1
            c[_edge(a, b)] -= 1
        else:
            raise ValueError('Unknown chart token: ' + token)
    return _clean(c)


def _factor_edges(factor):
    kind, data = factor
    if kind == 'Q':
        a, b, i, j = data
        return Counter((_edge(a, b, i), _edge(b, a, j)))
    if kind == 'J':
        a, b, c, i, j, k = data
        return Counter((_edge(a, b, i), _edge(b, c, j), _edge(c, a, k)))
    if kind == 'edge':
        return Counter((tuple(data),))
    raise ValueError(kind)


def _format_factor(factor):
    kind, x = factor
    if kind == 'Q':
        a, b, i, j = x
        return f'g_uu^{{{a}{b}}}' if i == j == 'u' else f'Q_{{{i}{j}}}^{{{a}{b}}}'
    if kind == 'J':
        a, b, c, i, j, k = x
        return f'J_{{{i}{j}{k}}}^{{{a}{b}{c}}}'
    a, b, derivative, axis = x
    return (f'(nabla_{{{derivative}}} e_{axis}^{{{a}{b}}})'
            if derivative else f'e_{axis}^{{{a}{b}}}')


def _actions(c):
    plain = sorted(k for k, n in c.items() if n > 0 and not k[2])
    result = []
    for e in plain:
        a, b, _, i = e
        for f in plain:
            if f[:2] == (b, a) and a < b:
                result.append(('Q', (a, b, i, f[3])))
    for e in plain:
        a, b, _, i = e
        for f in plain:
            if f[0] != b or f[1] == a:
                continue
            z = f[1]
            if a != min(a, b, z):
                continue
            for g in plain:
                if g[:2] == (z, a):
                    result.append(('J', (a, b, z, i, f[3], g[3])))
    return sorted(set(result), key=lambda x: (x[0] != 'Q', x))


def _contract(text, ordering_policy=None):
    original = _expand_source(text)
    if any(n < 0 for n in original.values()):
        raise ValueError('Uncancelled inverse anchor in source: ' + text)
    left = original.copy()
    factors, trace = [], []
    while True:
        candidates = _actions(left)
        if not candidates:
            break
        index = 0 if ordering_policy is None else int(ordering_policy(candidates, dict(left)))
        if not 0 <= index < len(candidates):
            raise ValueError('Ordering policy returned an illegal action')
        selected = candidates[index]
        before = _signature(left)
        need = _factor_edges(selected)
        if any(left[k] < v for k, v in need.items()):
            raise AssertionError('Action would consume an absent edge')
        left.subtract(need)
        left = _clean(left)
        factors.append(selected)
        trace.append({'rule': selected[0], 'object': _format_factor(selected),
                      'edges_before': sum(n for _, n in before),
                      'edges_after': sum(left.values())})
    for e, n in sorted(left.items()):
        factors.extend(('edge', e) for _ in range(n))
    factors = tuple(sorted(factors))
    restored = Counter()
    for f in factors:
        restored.update(_factor_edges(f))
    if _signature(restored) != _signature(original):
        raise AssertionError('Exact expansion certificate failed')
    return factors, trace, original


def _energy_name(band, derivative):
    return (f'd_{{{derivative}}}E_{band}' if derivative else f'E_{band}')


def _linear_energy(coefficients, derivative):
    """Collect exact linear energy jets; write zero-sum blocks as gaps."""
    c = {b: n for b, n in coefficients.items() if n}
    if not c:
        return '0', False
    parts = []
    gap = len(c) > 1 and sum(c.values(), Fraction()) == 0
    anchor = min(c)
    if gap:
        for b, n in sorted(c.items()):
            if b == anchor:
                continue
            obj = f'({_energy_name(b, derivative)} - {_energy_name(anchor, derivative)})'
            parts.append(f'({n})*{obj}')
        # Exact expansion of the displayed gap representation.
        back = defaultdict(Fraction)
        for b, n in c.items():
            if b != anchor:
                back[b] += n
                back[anchor] -= n
        if dict(back) != c:
            raise AssertionError('Energy-gap collection failed')
    else:
        parts = [f'({n})*{_energy_name(b, derivative)}' for b, n in sorted(c.items())]
    return ' + '.join(parts), gap


def run(out: Path, ordering_policy=None) -> dict:
    start = time.perf_counter()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    payload = SOURCE.read_bytes()
    rows = list(csv.DictReader(payload.decode('utf-8-sig').splitlines()))
    cache = {}
    groups = defaultdict(lambda: defaultdict(Fraction))
    original_coefficients = defaultdict(Fraction)
    source_groups = set()
    original_anchor_ratios = 0
    original_factor_count = 0
    for row in rows:
        geom = row['geometry']
        if geom not in cache:
            cache[geom] = _contract(geom, ordering_policy)
        factors, _, expanded = cache[geom]
        energy_band, energy_derivative = row['energy'].split(':')
        energy_derivative = energy_derivative[2:] if energy_derivative.startswith('D_') else ''
        scalar_key = (row['first'], int(row['wu']), int(row['wv']), row['alpha'],
                      row['beta'], row['phase'], energy_band, energy_derivative)
        coefficient = Fraction(row['coefficient'])
        group_key = (int(row['bands']), factors)
        groups[group_key][scalar_key] += coefficient
        original_coefficients[(int(row['bands']), _signature(expanded), scalar_key)] += coefficient
        source_groups.add((int(row['bands']), geom))
        original_anchor_ratios += geom.count('R')
        original_factor_count += len(list(filter(None, geom.split('*'))))
    restored_coefficients = defaultdict(Fraction)
    output = []
    gap_blocks = 0
    for (bands, factors), terms in sorted(groups.items(), key=lambda x: str(x[0])):
        terms = {k: v for k, v in terms.items() if v}
        if not terms:
            continue
        restored = Counter()
        for f in factors:
            restored.update(_factor_edges(f))
        weight_groups = defaultdict(lambda: defaultdict(Fraction))
        exact_terms = []
        for scalar_key, value in sorted(terms.items()):
            *weight, band, derivative = scalar_key
            weight_groups[(*weight, derivative)][band] += value
            restored_coefficients[(bands, _signature(restored), scalar_key)] += value
            exact_terms.append({'scalar_key': scalar_key, 'coefficient': str(value)})
        scalar_strings = []
        for key, coefficients in sorted(weight_groups.items()):
            first, wu, wv, alpha, beta, phase, derivative = key
            energy, gap = _linear_energy(coefficients, derivative)
            gap_blocks += int(gap)
            if energy != '0':
                w = f'W_{{{wu},{wv}}}^{{{alpha},{beta};{first}}}'
                scalar_strings.append(f'{"i*" if phase == "i" else ""}{w}*({energy})')
        geometry = ' * '.join(_format_factor(f) for f in factors) or '1'
        output.append({'bands': bands, 'geometry': geometry,
                       'factors': factors, 'coefficient': ' + '.join(scalar_strings),
                       'exact_scalar_terms': exact_terms,
                       'residual_covariant_edges': sum(f[0] == 'edge' for f in factors),
                       'fully_named_geometry': all(f[0] != 'edge' for f in factors)})
    expected = {k: v for k, v in original_coefficients.items() if v}
    actual = {k: v for k, v in restored_coefficients.items() if v}
    if expected != actual:
        raise AssertionError('Complete exact scalar-and-geometry regrouping failed')
    certificates = [{'source_geometry': source, 'output_geometry':
                     ' * '.join(_format_factor(f) for f in data[0]) or '1',
                     'steps': data[1], 'exact_laurent_identity': True}
                    for source, data in sorted(cache.items())]
    limitations = [
        'This is the saved three-band regulated mixed q1 q2 chart, not arbitrary-band nonlinear conductivity.',
        'Q_ij^{ab}=e_i^{ab}e_j^{ba}=g_ij^{ab}-i Omega_ij^{ab}/2 follows the saved chart convention.',
        'J is the ordered dipole triangle and is not relabelled as the symmetric T tensor.',
        'Residual covariant derivative edges remain explicit; no derivative commutation or integration by parts is used.',
        'W Taylor coefficients are opaque scalar atoms; their rational/occupation expansion is not simplified here.',
        'Exact certificates prove equivalence to the saved chart; they are not an independent derivation of the response.',
        'The source anchor chart assumes nonzero anchor dipoles. The polynomial rewrite introduces no anchor denominators.',
    ]
    result = {
        'status': 'EXACT_PARTIAL_GEOMETRIC_REDUCTION',
        'source': str(SOURCE.relative_to(ROOT)),
        'source_sha256': hashlib.sha256(payload).hexdigest(),
        'source_rows': len(rows), 'source_displayed_geometry_groups': len(source_groups),
        'output_geometry_groups': len(output),
        'fully_named_geometry_groups': sum(x['fully_named_geometry'] for x in output),
        'metric_curvature_only_groups': sum(all(f[0] == 'Q' for f in x['factors']) for x in output),
        'groups_containing_ordered_triangles': sum(any(f[0] == 'J' for f in x['factors']) for x in output),
        'groups_with_residual_covariant_edges': sum(not x['fully_named_geometry'] for x in output),
        'input_anchor_ratio_occurrences_across_rows': original_anchor_ratios,
        'output_anchor_denominators': 0,
        'source_factor_occurrences_across_rows': original_factor_count,
        'output_factors_across_distinct_source_geometries': sum(len(data[0]) for data in cache.values()),
        'output_factors_across_collected_geometry_groups': sum(len(x['factors']) for x in output),
        'exact_unique_geometry_certificates': len(certificates),
        'exact_row_expansion_checks': len(rows),
        'exact_complete_regrouping': True,
        'energy_blocks_collected_as_gap_derivatives': gap_blocks,
        'limitations': limitations,
    }
    (out/'all_expressions.json').write_text(json.dumps(output, indent=2), encoding='utf-8')
    (out/'certificates.json').write_text(json.dumps(certificates, indent=2), encoding='utf-8')
    definitions = ('Q_ij^{ab} = e_i^{ab} e_j^{ba} = g_ij^{ab} - i Omega_ij^{ab}/2\n'
                   'J_ijk^{abc} = e_i^{ab} e_j^{bc} e_k^{ca}\n'
                   'nabla derivatives retain their written order; W retains the source Taylor-coefficient definition.\n')
    text = definitions + '\n' + '\n\n'.join(
        f'{n+1}. ({x["bands"]} distinct band labels)\n{x["geometry"]}\n  * [{x["coefficient"]}]'
        for n, x in enumerate(output))
    (out/'all_expressions.txt').write_text(text, encoding='utf-8')
    result['elapsed_seconds'] = time.perf_counter() - start
    (out/'results.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    return result
