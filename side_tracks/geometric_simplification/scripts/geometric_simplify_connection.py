"""Exact first-derivative connection reduction of the saved mixed-q chart.

No execution at import. The accounted caller invokes ``run(out)``. This adds
supplied, exactly checked identities; it does not train or claim an ML gain.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path
import time

import sympy as s
import geometric_simplify_nonlinear as base


DEFINITIONS = r"""All band pairs below are distinct. A_i=i U^dagger partial_i U and
nabla_k A_j^{ab}=partial_k A_j^{ab}-i(A_k^{aa}-A_k^{bb}) A_j^{ab}.
Qdip_ij^{ab}=e_i^{ab} e_j^{ba}=-Qpaper_ij^{ba}=-g_ij^{ba}+i Omega_ij^{ba}/2.
Cdip_i,kj^{ab}=e_i^{ab} nabla_k e_j^{ba}=-Cpaper_i,kj^{ba}.
Cpaper_i,kj^{ab}=Gamma_i,kj^{ab}+i(T_ikj^{ab}+Gammatilde_i,kj^{ab}/2)+K_i,kj^{ab}.
Gamma_i,kj=(partial_k g_ij+partial_j g_ik-partial_i g_kj)/2.
Gammatilde_i,kj=-(partial_k Omega_ij+partial_j Omega_ik)/3.
K_i,kj=tau_i,kj/2-Re(tau_k,ji+tau_j,ki)/2+i Im(tau_k,ji+tau_j,ki)/6.
tau_i,kj=Cpaper_i,kj-Cpaper_i,jk; T is the symmetric six-permutation mean Im(Cpaper).
tau_i,kj^{ab}=-i sum_{l != a,b} e_i^{ba}(e_k^{al}e_j^{lb}-e_j^{al}e_k^{lb}).
J_ijk^{abc}=e_i^{ab}e_j^{bc}e_k^{ca}; it is an ordered triangle, not T.
The g,Omega,T,tau symbols in these definitions use the manuscript projector conventions.
Unpaired differentiated edges remain explicit. No integration by parts or derivative commutation.
W coefficients retain the saved chart's definitions and are opaque scalar atoms here.
"""


def exact_connection_proofs():
    """Generic three-band eigenframe algebra and six-permutation decomposition."""
    def matrix(name):
        # Off-diagonal entries are independent: a stronger polynomial check
        # than restricting opposite entries to complex conjugates. Diagonal
        # connection entries vanish in the chosen local phase gauge.
        return s.Matrix(3, 3, lambda i, j: s.Integer(0) if i == j
                        else s.Symbol(f'{name}{i}{j}'))
    x, k, j, dj = (matrix(z) for z in ('X', 'K', 'J', 'dJ'))
    pa, pb = s.diag(1, 0, 0), s.diag(0, 1, 0)
    comm = lambda a, b: a*b-b*a
    dp = lambda a, p: -s.I*comm(a, p)
    pax, pak, pbj = dp(x, pa), dp(k, pa), dp(j, pb)
    pbkj = -s.I*comm(dj, pb)-comm(k, comm(j, pb))
    q_lhs = s.trace(pb*pax*pbj)
    q_rhs = -x[1, 0]*j[0, 1]
    c_lhs = s.trace(pb*pax*pbkj+pb*pax*pak*pbj)
    c_rhs = -x[1, 0]*dj[0, 1]
    q_residual = s.expand(q_lhs-q_rhs)
    c_residual = s.expand(c_lhs-c_rhs)
    assert q_residual == 0 and c_residual == 0
    # The jet decomposition U^dagger partial_k partial_j P U used above
    # keeps its derivative order. No Maurer-Cartan interchange is needed.
    perms = tuple(itertools.permutations('ikj'))
    real = {p: s.Symbol('r_'+''.join(p), real=True) for p in perms}
    imag = {p: s.Symbol('z_'+''.join(p), real=True) for p in perms}
    cv = lambda a, b, c: real[a, b, c]+s.I*imag[a, b, c]
    dg = lambda d, a, b: real[a, d, b]+real[b, d, a]
    dom = lambda d, a, b: -2*(imag[a, d, b]-imag[b, d, a])
    tor = lambda a, b, c: cv(a, b, c)-cv(a, c, b)
    gamma = (dg('k', 'i', 'j')+dg('j', 'i', 'k')-dg('i', 'k', 'j'))/2
    gt = -(dom('k', 'i', 'j')+dom('j', 'i', 'k'))/3
    tensor = sum(imag.values())/6
    tsum = tor('k', 'j', 'i')+tor('j', 'k', 'i')
    contorsion = tor('i', 'k', 'j')/2-s.re(tsum)/2+s.I*s.im(tsum)/6
    decomposition_residual = s.expand(cv('i', 'k', 'j')-
                                     gamma-s.I*(tensor+gt/2)-contorsion)
    assert decomposition_residual == 0
    return dict(status='EXACT_POLYNOMIAL_IDENTITIES',
                Q_lhs=str(s.expand(q_lhs)), Q_rhs=str(q_rhs), Q_residual=str(q_residual),
                C_lhs=str(s.expand(c_lhs)), C_rhs=str(c_rhs), C_residual=str(c_residual),
                decomposition_residual=str(decomposition_residual),
                matrix_size=3, local_connection_gauge='diagonal zero at the point',
                entries='independent complex off-diagonal variables; Hermitian case included',
                scope='all distinct-band pairs by relabelling; intermediate-band cancellation explicit',
                compatibility='partial_k Q_ij=C_i,kj+conjugate(C_j,ki)',
                derivative_order='k acts on j; never interchanged')


def factor_edges(factor):
    kind, x = factor
    if kind == 'C':
        a, b, i, k, j = x
        return Counter((base._edge(a, b, i), base._edge(b, a, j, k)))
    return base._factor_edges(factor)


def format_factor(factor):
    kind, x = factor
    if kind in ('dQ', 'dJ'):
        return f'partial_{{{x[-1]}}}('+format_factor((kind[1:], x[:-1]))+')'
    if kind == 'Q':
        a, b, i, j = x
        return f'Qdip_{{{i}{j}}}^{{{a}{b}}}'
    if kind == 'C':
        a, b, i, k, j = x
        return f'Cdip_{{{i},{k}{j}}}^{{{a}{b}}}'
    return base._format_factor(factor)


def extended_actions(c, include_c=True):
    actions = list(base._actions(c))
    if include_c:
        plain = sorted(e for e, n in c.items() if n > 0 and not e[2])
        once = sorted(e for e, n in c.items() if n > 0 and len(e[2]) == 1)
        for a, b, _, i in plain:
            for e in once:
                if e[:2] == (b, a):
                    actions.append(('C', (a, b, i, e[2], e[3])))
    # Singles make the dynamic program enumerate every legal factorization.
    actions.extend(('edge', e) for e, n in c.items() if n > 0)
    return tuple(sorted(set(actions)))


@lru_cache(None)
def optimal_factorization(signature, include_c=True):
    if not signature:
        return ()
    c = Counter(dict(signature))
    choices = []
    for action in extended_actions(c, include_c):
        need = factor_edges(action)
        if any(c[e] < n for e, n in need.items()):
            continue
        remaining = c.copy()
        remaining.subtract(need)
        rest = optimal_factorization(base._signature(remaining), include_c)
        choices.append(tuple(sorted((action,)+rest)))
    # Exhaustive optimum within the supplied local rules. Residual edges are
    # the secondary objective; no claim about all geometric identities.
    return min(choices, key=lambda f: (len(f), sum(x[0] == 'edge' for x in f), f))


def _restored(factors):
    result = Counter()
    for factor in factors:
        result.update(factor_edges(factor))
    return base._signature(result)


def _run_raw(out):
    started = time.perf_counter()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    proofs = exact_connection_proofs()
    payload = base.SOURCE.read_bytes()
    rows = list(csv.DictReader(payload.decode('utf-8-sig').splitlines()))
    cache, before = {}, {}
    groups = defaultdict(lambda: defaultdict(Fraction))
    original = defaultdict(Fraction)
    source_groups = set()
    for row in rows:
        geometry = row['geometry']
        if geometry not in cache:
            edges = base._expand_source(geometry)
            assert all(n >= 0 for n in edges.values()), 'Uncancelled anchor denominator'
            sig = base._signature(edges)
            factors = optimal_factorization(sig, True)
            assert _restored(factors) == sig
            cache[geometry] = (factors, sig)
            before[geometry] = optimal_factorization(sig, False)
        factors, sig = cache[geometry]
        band, derivative = row['energy'].split(':')
        derivative = derivative[2:] if derivative.startswith('D_') else ''
        assert row['phase'] in ('1', 'i'), 'Unsupported scalar phase'
        scalar = (row['first'], int(row['wu']), int(row['wv']), row['alpha'],
                  row['beta'], row['phase'], band, derivative)
        bands = int(row['bands'])
        coefficient = Fraction(row['coefficient'])
        groups[bands, factors][scalar] += coefficient
        original[bands, sig, scalar] += coefficient
        source_groups.add((bands, geometry))
    restored = defaultdict(Fraction)
    output = []
    for (bands, factors), coefficients in sorted(groups.items(), key=lambda z: str(z[0])):
        coefficients = {k: v for k, v in coefficients.items() if v}
        if not coefficients:
            continue
        weights = defaultdict(lambda: defaultdict(Fraction))
        exact_terms = []
        for scalar, value in sorted(coefficients.items()):
            *weight, band, derivative = scalar
            weights[(*weight, derivative)][band] += value
            restored[bands, _restored(factors), scalar] += value
            exact_terms.append(dict(scalar_key=scalar, coefficient=str(value)))
        scalar_strings = []
        for key, band_coefficients in sorted(weights.items()):
            first, wu, wv, alpha, beta, phase, derivative = key
            energy, _ = base._linear_energy(band_coefficients, derivative)
            if energy != '0':
                scalar_strings.append(f'{"i*" if phase == "i" else ""}'
                                      f'W_{{{wu},{wv}}}^{{{alpha},{beta};{first}}}*({energy})')
        output.append(dict(bands=bands, factors=factors,
                           geometry=' * '.join(map(format_factor, factors)) or '1',
                           coefficient=' + '.join(scalar_strings), exact_scalar_terms=exact_terms,
                           fully_named_geometry=all(f[0] != 'edge' for f in factors),
                           residual_covariant_edges=sum(f[0] == 'edge' for f in factors),
                           connection_factors=sum(f[0] == 'C' for f in factors),
                           manuscript_QC_prefactor_sign=(-1)**sum(f[0] in ('Q', 'C') for f in factors)))
    expected = {k: v for k, v in original.items() if v}
    actual = {k: v for k, v in restored.items() if v}
    assert expected == actual, 'Complete scalar/geometry regrouping failed'
    certificates = []
    for geometry, (factors, sig) in sorted(cache.items()):
        old = before[geometry]
        certificates.append(dict(source_geometry=geometry, factors=factors,
            raw_edge_signature=sig, restored_edge_signature=_restored(factors),
            exact_backexpansion=True, factor_count_optimal_within_QJC_rules=True,
            previous_QJ_optimal_factors=len(old), new_QJC_optimal_factors=len(factors),
            previously_fully_named=all(f[0] != 'edge' for f in old),
            fully_named=all(f[0] != 'edge' for f in factors)))
    evidence = base.ROOT/'tmp/colleague-phu-phase5-3efde62/src/qgeom/geometry/multistate_invariants.py'
    evidence_forms = evidence.with_name('multistate_forms.py')
    definitions_evidence = {str(p.relative_to(base.ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                            for p in (evidence, evidence_forms)}
    result = dict(status='EXACT_PARTIAL_CONNECTION_REDUCTION',
        source=str(base.SOURCE.relative_to(base.ROOT)), source_sha256=hashlib.sha256(payload).hexdigest(),
        definition_sources_sha256=definitions_evidence, source_rows=len(rows),
        source_displayed_geometry_groups=len(source_groups), output_geometry_groups=len(output),
        fully_named_geometry_groups=sum(x['fully_named_geometry'] for x in output),
        groups_with_residual_covariant_edges=sum(not x['fully_named_geometry'] for x in output),
        groups_containing_connection=sum(x['connection_factors'] > 0 for x in output),
        groups_containing_ordered_triangles=sum(any(f[0] == 'J' for f in x['factors']) for x in output),
        source_groups_named_before_C=sum(all(f[0] != 'edge' for f in before[g]) for _, g in source_groups),
        source_groups_named_after_C=sum(all(f[0] != 'edge' for f in cache[g][0]) for _, g in source_groups),
        newly_named_source_groups=sum(any(f[0] == 'edge' for f in before[g]) and
                                     all(f[0] != 'edge' for f in cache[g][0]) for _, g in source_groups),
        exact_geometry_certificates=len(certificates), exact_complete_regrouping=True,
        proof_residuals={k: proofs[k] for k in ('Q_residual', 'C_residual', 'decomposition_residual')},
        dp_cache_states=optimal_factorization.cache_info().currsize,
        max_edges_per_source_monomial=max(sum(n for _, n in sig) for _, sig in cache.values()),
        output_factors_across_collected_groups=sum(len(x['factors']) for x in output),
        method='exhaustive dynamic programming over supplied Q/J/C factors; classical, no retraining',
        optimality='minimum factor count, then minimum residual-edge count, within these rules only',
        limitations=['Saved three-band regulated q1 q2 chart only; equivalence is to that saved expansion.',
                     'Ordered triangles remain J and are not renamed T.',
                     'Higher covariant derivative edges may remain; no commutation or integration by parts.',
                     'Energy W factors remain opaque; no independent Kubo labels are generated.',
                     'Qdip and Cdip have the opposite sign and swapped bands relative to manuscript Q and C.',
                     'No ML improvement is inferred from adding a stronger supplied identity.'])
    (out/'matrix_and_decomposition_proofs.json').write_text(json.dumps(proofs, indent=2), encoding='utf-8')
    (out/'certificates.json').write_text(json.dumps(certificates, indent=2), encoding='utf-8')
    (out/'all_expressions.json').write_text(json.dumps(output, indent=2), encoding='utf-8')
    text = DEFINITIONS+'\n\n'+'\n\n'.join(
        f'{index+1}. ({item["bands"]} distinct bands)\n{item["geometry"]}\n  * [{item["coefficient"]}]'
        for index, item in enumerate(output))
    (out/'all_expressions.txt').write_text(text, encoding='utf-8')
    result['elapsed_seconds'] = time.perf_counter()-started
    (out/'results.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    return result


def _expanded_with_connections(factors):
    import geometric_simplify_derivatives as derivative
    expanded_factors = []
    for factor in factors:
        if factor[0] == 'C':
            expanded_factors.extend(('edge', e) for e, n in factor_edges(factor).items()
                                    for _ in range(n))
        else:
            expanded_factors.append(factor)
    return derivative._expanded_factors(tuple(expanded_factors))


def _run_followup(out, source_json):
    """Keep collected dQ/dJ atoms and optimally package their residual edges."""
    import geometric_simplify_derivatives as derivative
    started = time.perf_counter()
    out, source_json = Path(out), Path(source_json)
    out.mkdir(parents=True, exist_ok=True)
    proofs = exact_connection_proofs()
    payload = source_json.read_bytes()
    source = json.loads(payload)
    groups = defaultdict(lambda: defaultdict(Fraction))
    expected, actual = defaultdict(Fraction), defaultdict(Fraction)
    certificates = []
    newly_named = 0
    for index, item in enumerate(source):
        old = tuple((kind, tuple(data)) for kind, data in item['factors'])
        named_derivatives = tuple(f for f in old if f[0] in ('dQ', 'dJ'))
        edges = Counter()
        for factor in old:
            if factor[0] not in ('dQ', 'dJ'):
                edges.update(factor_edges(factor))
        packed = optimal_factorization(base._signature(edges), True)
        new = tuple(sorted(named_derivatives+packed))
        old_expansion = derivative._expanded_factors(old)
        new_expansion = _expanded_with_connections(new)
        assert old_expansion == new_expansion, 'Followup geometry certificate failed'
        old_named = all(f[0] != 'edge' for f in old)
        new_named = all(f[0] != 'edge' for f in new)
        newly_named += int(new_named and not old_named)
        certificates.append(dict(source_group=index+1, old_factors=old, new_factors=new,
            exact_backexpansion=True, expanded_monomials=len(old_expansion),
            named_derivative_factors_preserved=len(named_derivatives),
            previous_factor_count=len(old), new_factor_count=len(new),
            previously_fully_named=old_named, fully_named=new_named))
        for term in item['exact_scalar_terms']:
            scalar = tuple(term['scalar_key'])
            assert scalar[5] in ('1', 'i'), 'Unsupported scalar phase'
            value = Fraction(term['coefficient'])
            groups[item['bands'], new][scalar] += value
            for monomial, coefficient in old_expansion.items():
                expected[(item['bands'], scalar, monomial)] += value*coefficient
    output = []
    for (bands, factors), terms in sorted(groups.items(), key=lambda pair: str(pair[0])):
        terms = {k: v for k, v in terms.items() if v}
        if not terms:
            continue
        expansion = _expanded_with_connections(factors)
        for scalar, value in terms.items():
            for monomial, coefficient in expansion.items():
                actual[(bands, scalar, monomial)] += value*coefficient
        output.append(dict(bands=bands, factors=factors,
            geometry=' * '.join(map(format_factor, factors)) or '1',
            coefficient=' + '.join(f'({c})*{derivative._scalar_text(k)}' for k, c in sorted(terms.items())),
            exact_scalar_terms=[dict(scalar_key=k, coefficient=str(c)) for k, c in sorted(terms.items())],
            fully_named_geometry=all(f[0] != 'edge' for f in factors),
            residual_covariant_edges=sum(f[0] == 'edge' for f in factors),
            connection_factors=sum(f[0] == 'C' for f in factors),
            has_named_derivative=any(f[0] in ('dQ', 'dJ') for f in factors),
            manuscript_QC_prefactor_sign=(-1)**sum(f[0] in ('Q', 'C', 'dQ') for f in factors)))
    expected = {k: v for k, v in expected.items() if v}
    actual = {k: v for k, v in actual.items() if v}
    assert expected == actual, 'Full followup scalar/geometry certificate failed'
    evidence = base.ROOT/'tmp/colleague-phu-phase5-3efde62/src/qgeom/geometry/multistate_invariants.py'
    result = dict(status='EXACT_DERIVATIVE_AND_CONNECTION_PARTIAL_REDUCTION',
        source=str(source_json), source_sha256=hashlib.sha256(payload).hexdigest(),
        definition_source=str(evidence.relative_to(base.ROOT)),
        definition_source_sha256=hashlib.sha256(evidence.read_bytes()).hexdigest(),
        source_geometry_groups=len(source), output_geometry_groups=len(output),
        source_fully_named_geometry_groups=sum(x['fully_named_geometry'] for x in source),
        fully_named_geometry_groups=sum(x['fully_named_geometry'] for x in output),
        groups_with_residual_covariant_edges=sum(not x['fully_named_geometry'] for x in output),
        newly_named_source_groups=newly_named,
        groups_containing_connection=sum(x['connection_factors'] > 0 for x in output),
        groups_containing_ordered_triangles=sum(any(f[0] in ('J', 'dJ') for f in x['factors']) for x in output),
        groups_with_named_Q_or_J_derivatives=sum(x['has_named_derivative'] for x in output),
        exact_geometry_certificates=len(certificates), exact_complete_regrouping=True,
        exact_compared_nonzero_formal_monomial_scalar_terms=len(expected),
        proof_residuals={k: proofs[k] for k in ('Q_residual', 'C_residual', 'decomposition_residual')},
        dp_cache_states=optimal_factorization.cache_info().currsize,
        input_factor_count=sum(len(x['factors']) for x in source),
        output_factor_count=sum(len(x['factors']) for x in output),
        method='classical exact Q/J/C dynamic programming; previously collected dQ/dJ remain atomic',
        optimality='minimum factor count then residual-edge count for the remaining edges within supplied Q/J/C rules',
        limitations=['Equality is to the saved regulated three-band chart, not independent Kubo validation.',
                     'J and dJ are ordered triangles and their derivatives, not the symmetric T tensor.',
                     'Residual higher covariant derivative edges remain; no derivative commutation or IBP.',
                     'W energy factors remain opaque and all source scalar atoms are retained.',
                     'Qdip, dQdip and Cdip have minus signs and swapped bands relative to manuscript Q/C.',
                     'This pass adds supplied exact identities; it makes no ML advantage claim.'])
    (out/'matrix_and_decomposition_proofs.json').write_text(json.dumps(proofs, indent=2), encoding='utf-8')
    (out/'certificates.json').write_text(json.dumps(certificates, indent=2), encoding='utf-8')
    (out/'all_expressions.json').write_text(json.dumps(output, indent=2), encoding='utf-8')
    text = DEFINITIONS+'\n\n'+'\n\n'.join(
        f'{index+1}. ({item["bands"]} distinct bands)\n{item["geometry"]}\n  * [{item["coefficient"]}]'
        for index, item in enumerate(output))
    (out/'all_expressions.txt').write_text(text, encoding='utf-8')
    result['elapsed_seconds'] = time.perf_counter()-started
    (out/'results.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    return result


def run(out, source_json=None):
    return _run_raw(out) if source_json is None else _run_followup(out, source_json)
