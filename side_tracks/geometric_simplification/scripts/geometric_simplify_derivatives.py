"""Exact reverse-Leibniz collection in the saved nonlinear mixed-q response.

Only full pair/triangle cycles are differentiated into ordinary derivatives of
gauge-invariant Q/J. Individual dipole covariant derivative order is retained.
No execution at import; invoke run(out) through an accounted experiment driver.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path
import time

from geometric_simplify_nonlinear import _factor_edges, _format_factor, _actions

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'workflow/work/GEOMETRIC_SIMPLIFY/compare-01/nonlinear/optimal_contraction_search/all_expressions.json'


def _mono(edges):
    return tuple(sorted(edges))


@lru_cache(maxsize=20000)
def _shuffles(strings):
    """All interleavings preserving each individual covariant derivative order."""
    if not any(strings):
        return ('',)
    values = set()
    for j, word in enumerate(strings):
        if word:
            rest = list(strings)
            rest[j] = word[1:]
            values.update(word[0] + s for s in _shuffles(tuple(rest)))
    return tuple(sorted(values))


def _base_edges(kind, data):
    if kind == 'dQ':
        a, b, i, j, _word = data
        return ((a, b, '', i), (b, a, '', j))
    a, b, c, i, j, k, _word = data
    return ((a, b, '', i), (b, c, '', j), (c, a, '', k))


@lru_cache(maxsize=50000)
def _derivative_expansion(kind, data):
    poly = {_mono(_base_edges(kind, data)): 1}
    # Word is outermost derivative first, matching the saved chart convention.
    for axis in reversed(data[-1]):
        new = defaultdict(int)
        for monomial, coefficient in poly.items():
            for j, (a, b, derivative, i) in enumerate(monomial):
                term = list(monomial)
                term[j] = (a, b, axis + derivative, i)
                new[_mono(term)] += coefficient
        poly = dict(new)
    return tuple(sorted(poly.items()))


@lru_cache(maxsize=50000)
def _pattern(key):
    kind, data, rest = key
    return tuple((_mono(monomial + rest), coefficient)
                 for monomial, coefficient in _derivative_expansion(kind, data))


@lru_cache(maxsize=20000)
def _candidates(monomial):
    result = set()
    count = len(monomial)
    # Pair contractions with one or more distributed derivatives.
    for p, q in itertools.combinations(range(count), 2):
        e, f = monomial[p], monomial[q]
        if e[0] == f[1] and e[1] == f[0] and e[0] < e[1] and (e[2] or f[2]):
            rest = tuple(monomial[n] for n in range(count) if n not in (p, q))
            for word in _shuffles((e[2], f[2])):
                result.add(('dQ', (e[0], e[1], e[3], f[3], word), rest))
        elif e[0] == f[1] and e[1] == f[0] and f[0] < f[1] and (e[2] or f[2]):
            rest = tuple(monomial[n] for n in range(count) if n not in (p, q))
            for word in _shuffles((f[2], e[2])):
                result.add(('dQ', (f[0], f[1], f[3], e[3], word), rest))
    # Ordered triangle cycles. Keep the smallest band first, do not conjugate.
    for slots in itertools.combinations(range(count), 3):
        es = [monomial[n] for n in slots]
        if not any(e[2] for e in es):
            continue
        for e, f, g in itertools.permutations(es):
            if (e[1] == f[0] and f[1] == g[0] and g[1] == e[0]
                    and len({e[0], e[1], f[1]}) == 3
                    and e[0] == min(e[0], e[1], f[1])):
                rest = tuple(monomial[n] for n in range(count) if n not in slots)
                for word in _shuffles((e[2], f[2], g[2])):
                    result.add(('dJ', (e[0], e[1], f[1], e[3], f[3], g[3], word), rest))
    return tuple(sorted(result))


def _best_extraction(poly):
    candidates = set()
    for monomial in poly:
        candidates.update(_candidates(monomial))
    best = None
    for key in sorted(candidates):
        pattern = _pattern(key)
        ratios = Counter(poly.get(m, Fraction()) / n for m, n in pattern if poly.get(m))
        old_count = sum(bool(poly.get(m)) for m, _ in pattern)
        for multiplier, frequency in ratios.items():
            if frequency < 2:
                continue
            after_count = sum(bool(poly.get(m, Fraction()) - multiplier * n) for m, n in pattern)
            gain = old_count - after_count - 1  # The extracted named term costs one.
            if gain <= 0:
                continue
            # Prefer the largest exact term reduction, then simpler derivative.
            score = (gain, frequency, -len(key[1][-1]), -len(pattern))
            if best is None or score > best[0]:
                best = (score, key, multiplier, pattern)
    return best


def _plain_factors(monomial):
    left = Counter(monomial)
    factors = []
    while True:
        actions = _actions(left)
        if not actions:
            break
        # Greedy compact cycle packaging only; no learned search is claimed here.
        action = min(actions, key=lambda x: (x[0] != 'J', x))
        left.subtract(_factor_edges(action))
        left = Counter({e: n for e, n in left.items() if n})
        factors.append(action)
    for e, count in sorted(left.items()):
        factors.extend(('edge', e) for _ in range(count))
    return tuple(sorted(factors))


def _format(factor):
    kind, data = factor
    if kind not in ('dQ', 'dJ'):
        return _format_factor(factor)
    name = _format_factor((kind[1:], data[:-1]))
    return f'partial_{{{data[-1]}}}({name})'


def _expanded_factors(factors):
    poly = {(): 1}
    for kind, data in factors:
        if kind in ('dQ', 'dJ'):
            addition = _derivative_expansion(kind, data)
        else:
            expanded = _factor_edges((kind, data))
            addition = ((_mono(tuple(e for e, n in expanded.items() for _ in range(n))), 1),)
        new = defaultdict(int)
        for left, a in poly.items():
            for right, b in addition:
                new[_mono(left + right)] += a * b
        poly = dict(new)
    return poly


def _scalar_text(key):
    first, wu, wv, alpha, beta, phase, energy_band, derivative = key
    energy = f'partial_{{{derivative}}}E_{energy_band}' if derivative else f'E_{energy_band}'
    return f'{"i*" if phase == "i" else ""}W_{{{wu},{wv}}}^{{{alpha},{beta};{first}}}*{energy}'


def run(out: Path) -> dict:
    started = time.perf_counter()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    source_bytes = SOURCE.read_bytes()
    source = json.loads(source_bytes)
    blocks = defaultdict(lambda: defaultdict(Fraction))
    expected = defaultdict(Fraction)
    for group in source:
        factors = tuple((f[0], tuple(f[1])) for f in group['factors'])
        expansion = _expanded_factors(factors)
        for term in group['exact_scalar_terms']:
            key = (group['bands'], tuple(term['scalar_key']))
            coefficient = Fraction(term['coefficient'])
            if key[1][5] not in ('1', 'i'):
                raise ValueError('Unsupported scalar phase')
            for monomial, n in expansion.items():
                blocks[key][monomial] += n * coefficient
                expected[(key, monomial)] += n * coefficient
    blocks = {k: {m: c for m, c in p.items() if c} for k, p in blocks.items()}
    source_scalar_geometry_terms = sum(len(p) for p in blocks.values())
    collected = defaultdict(lambda: defaultdict(Fraction))
    certificates = []
    reductions = Counter()
    for key, poly in sorted(blocks.items()):
        named = defaultdict(Fraction)
        while True:
            best = _best_extraction(poly)
            if best is None:
                break
            score, candidate, coefficient, pattern = best
            kind, data, rest = candidate
            before = len(poly) + sum(bool(v) for v in named.values())
            for m, n in pattern:
                poly[m] = poly.get(m, Fraction()) - coefficient * n
                if not poly[m]:
                    del poly[m]
            named[candidate] += coefficient
            after = len(poly) + sum(bool(v) for v in named.values())
            if after >= before:
                raise AssertionError('Reverse-Leibniz extraction did not shorten expression')
            reductions[kind] += 1
            certificates.append({'scalar_block': key, 'named_object': _format((kind, data)),
                                 'other_edges': rest, 'coefficient': str(coefficient),
                                 'expanded_monomials': len(pattern),
                                 'term_count_before': before, 'term_count_after': after})
        bands, scalar = key
        for monomial, coefficient in poly.items():
            factors = _plain_factors(monomial)
            collected[(bands, factors)][scalar] += coefficient
        for (kind, data, rest), coefficient in named.items():
            if coefficient:
                factors = tuple(sorted(((kind, data),) + _plain_factors(rest)))
                collected[(bands, factors)][scalar] += coefficient
    actual = defaultdict(Fraction)
    result_groups = []
    for (bands, factors), terms in sorted(collected.items(), key=lambda item: str(item[0])):
        terms = {k: v for k, v in terms.items() if v}
        if not terms:
            continue
        expansion = _expanded_factors(factors)
        for scalar, coefficient in terms.items():
            for monomial, n in expansion.items():
                actual[((bands, scalar), monomial)] += n * coefficient
        result_groups.append({
            'bands': bands, 'geometry': ' * '.join(_format(f) for f in factors) or '1',
            'factors': factors,
            'coefficient': ' + '.join(f'({c})*{_scalar_text(k)}' for k, c in sorted(terms.items())),
            'exact_scalar_terms': [{'scalar_key': k, 'coefficient': str(c)} for k, c in sorted(terms.items())],
            'fully_named_geometry': all(f[0] != 'edge' for f in factors),
            'residual_covariant_edges': sum(f[0] == 'edge' for f in factors),
            'has_named_derivative': any(f[0] in ('dQ', 'dJ') for f in factors),
        })
    expected = {k: v for k, v in expected.items() if v}
    actual = {k: v for k, v in actual.items() if v}
    if actual != expected:
        missing = set(expected) ^ set(actual)
        raise AssertionError(f'Exact full reverse-Leibniz certificate failed; support difference {len(missing)}')
    after_scalar_terms = sum(len(g['exact_scalar_terms']) for g in result_groups)
    summary = {
        'status': 'EXACT_REVERSE_LEIBNIZ_PARTIAL_REDUCTION',
        'source': str(SOURCE.relative_to(ROOT)), 'source_sha256': hashlib.sha256(source_bytes).hexdigest(),
        'source_geometry_groups': len(source), 'source_scalar_geometry_terms': source_scalar_geometry_terms,
        'output_geometry_groups': len(result_groups), 'output_scalar_geometry_terms': after_scalar_terms,
        'scalar_geometry_term_reduction': source_scalar_geometry_terms - after_scalar_terms,
        'exact_extractions': len(certificates), 'Q_derivative_extractions': reductions['dQ'],
        'J_derivative_extractions': reductions['dJ'],
        'fully_named_geometry_groups': sum(g['fully_named_geometry'] for g in result_groups),
        'groups_with_residual_covariant_edges': sum(not g['fully_named_geometry'] for g in result_groups),
        'groups_with_named_Q_or_J_derivatives': sum(g['has_named_derivative'] for g in result_groups),
        'exact_complete_expansion_identity': True,
        'exact_compared_nonzero_formal_monomial_scalar_terms': len(expected),
        'assumptions': [
            'Nondegenerate scalar band dipoles have opposite U(1) connection charges on reverse links.',
            'The total connection charge of each complete pair/triangle cycle is zero; its covariant derivative is an ordinary derivative.',
            'Leibniz rule is exact. Individual ordered covariant derivative words are never commuted.',
        ],
        'limitations': [
            'Same saved three-band regulated mixed-q response; equality is certified relative to that source.',
            'Only exact reverse-Leibniz pair/triangle patterns with strict term-count reduction are extracted.',
            'Q derivatives equal the corresponding derivatives of g-i Omega/2; J derivatives remain ordered dipole triangles, not T.',
            'No integration by parts, new Kubo labels, T/torsion identity inference, or energy-kernel expansion is performed.',
            'W and distinct energy jets are held as independent scalar atoms; further scalar identities can enable additional reductions.',
            'This is deterministic exact collection, not a newly trained model or a proof of global minimality.',
        ],
    }
    (out/'all_expressions.json').write_text(json.dumps(result_groups, indent=2), encoding='utf-8')
    (out/'certificates.json').write_text(json.dumps(certificates, indent=2), encoding='utf-8')
    definitions = ('Q_ij^{ab}=g_ij^{ab}-i Omega_ij^{ab}/2; J is the ordered dipole triangle.\n'
                   'partial derivatives act on the entire named gauge-invariant object.\n'
                   'nabla derivatives on residual individual dipoles retain their original written order.\n\n')
    (out/'all_expressions.txt').write_text(definitions + '\n\n'.join(
        f'{n+1}. [{g["bands"]} distinct bands] {g["geometry"]}\n  * [{g["coefficient"]}]'
        for n, g in enumerate(result_groups)), encoding='utf-8')
    summary['elapsed_seconds'] = time.perf_counter() - started
    (out/'results.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    return summary
