"""Target-independent propagator pole bounds and affine basis inheritance."""
from collections import Counter
from itertools import product
from qgeom.discovery.spectral_ir import SpectralGraph


def compile_spectral_factors(raw_graph, basis_map):
    """Accept only construction and basis metadata, never targets or loaders.

    A conservative LCM of ordered band-path denominators is converted to real
    squared-modulus factors. Pair R^r A^a as |z|^(2 max(r,a)), NOT r+a.
    """
    graph = SpectralGraph(raw_graph)
    words = graph.ordered_words()
    variables = graph.variables
    gamma = raw_graph['settings']['gamma']
    if gamma <= 0 or len(variables) != len(raw_graph['band_labels']):
        raise ValueError('Positive broadening and one variable per band required')
    envelopes = Counter(); records = []; powers = []
    for wi, word in enumerate(words):
        powers.append(sum(s['affine_degree'] for s in word if s['kind']=='vertex'))
        # Vertices change indices. A closed trace ties the last index to first.
        vertex_count = sum(s['kind']=='vertex' for s in word)
        slots = max(1,vertex_count)
        for bands in product(range(len(variables)), repeat=slots):
            position = 0; counts = Counter()
            for slot in word:
                if slot['kind']=='vertex':
                    position += 1
                else:
                    counts[(bands[position % slots],slot['shift'],slot['branch'])] += 1
            envelopes |= counts
            records.append(dict(word=wi, bands=list(bands), complex_counts=[dict(variable=variables[b],shift=s,branch=k,count=v) for (b,s,k),v in sorted(counts.items())]))
    factors = []
    for b,shift in sorted({(b,s) for b,s,_ in envelopes}):
        r = envelopes[(b,shift,'retarded')]; a = envelopes[(b,shift,'advanced')]
        factors.append(dict(id=f'f{len(factors)}',kind='squared_modulus',variable=variables[b],shift=shift,gamma=gamma,
            definition=f'({variables[b]} - {shift})^2 + ({gamma})^2',degree=2,
            retarded_denominator=f'{shift} - {variables[b]} + i*{gamma}',
            advanced_denominator=f'{shift} - {variables[b]} - i*{gamma}',
            conjugate_partners=['retarded','advanced'],pre_pair_counts=dict(retarded=r,advanced=a),
            bound=max(r,a), count_type='conservative_LCM_upper_bound',
            nonvanishing=f'gamma={gamma}>0 implies factor>=gamma^2 on all real inputs',
            source_nodes=sorted({s['source'] for w in words for s in w if s['kind']=='pole' and s['shift']==shift})))
    audit = dict(status='COEFFICIENT_ENVELOPE_UNPROVEN',basis_map=basis_map,raw_vertex_affine_degrees=sorted(set(powers)))
    required = ('positive_affine_scale','fixed_full_rank_base','unregularized_column_scaled_lstsq')
    if not all(basis_map.get(k) is True for k in required) or not powers:
        return dict(status=audit['status'],variables=variables,factors=factors,raw_envelope=[f['bound'] for f in factors],coefficient_envelope=None,inheritance=audit,ordered_words=words,ledger=records)
    degrees = basis_map['degrees']
    if any(not isinstance(d,int) or d<0 for d in degrees):
        raise ValueError('Homogeneous nonnegative integer basis degrees required')
    deficit = max(0,max(degrees)-min(powers))
    raw_envelope = [f['bound'] for f in factors]
    if deficit:
        gap = basis_map.get('scale_factor')
        if not gap:
            return dict(status=audit['status'],inheritance=audit,raw_envelope=raw_envelope,factors=factors)
        factors.append(dict(gap,id=f'f{len(factors)}',bound=deficit,degree=1,count_type='affine_basis_inverse_bound'))
    audit.update(status='PROVEN_FOR_DECLARED_AFFINE_DESIGN',maximum_basis_degree=max(degrees),
        minimum_word_degree=min(powers),net_negative_affine_power=deficit,
        proof='Phi=Phi0 diag(lambda^d), dscale=d0 lambda^d, Phi/dscale=Phi0/d0 constant. Unregularized full-rank LS yields C=diag(lambda^-d)L0 y, with L0 constant. Every raw word contains lambda^v; only v-d<0 introduces gap poles. No target coefficient enters this argument.')
    return dict(status='METADATA_READY',variables=variables,factors=factors,raw_envelope=raw_envelope,
        coefficient_envelope=[f['bound'] for f in factors],inheritance=audit,ordered_words=words,ledger=records,
        rules=dict(addition='LCM componentwise max',multiplication='add multiplicities within each band path',derivative='order k resolvent becomes k+1 adjacent copies',conjugation='swap R/A and reverse adjoint word',real_denominator='max(R,A) squared-modulus powers'))


def denominator_schedule(metadata, config, n_train=96):
    bounds = metadata['coefficient_envelope']
    tuples = list(product(*(range(n+1) for n in bounds)))
    if len(tuples)>config['denominator_candidates_max']:
        return dict(status='FACTOR_FAMILY_TOO_LARGE',denominator_count=len(tuples),candidates=[])
    candidates = []
    for exponents in tuples:
        denominator_degree = sum(f['degree']*e for f,e in zip(metadata['factors'],exponents))
        for p in config['numerator_total_degrees']:
            count = (p+1)*(p+2)//2
            if count>config['max_numerator_parameters'] or n_train-count<config['minimum_training_residual_dof']:
                continue
            candidates.append(dict(id='e'+'_'.join(map(str,exponents))+f'_p{p:02d}',exponents=list(exponents),p=p,parameters=count,tier=p+denominator_degree))
    candidates.sort(key=lambda c:(c['tier'],c['parameters'],sum(c['exponents']),tuple(c['exponents']),c['p']))
    return dict(status='FROZEN_SCHEDULE',denominator_count=len(tuples),candidates=candidates,
                per_channel_cap=config['max_candidate_fits_per_channel'])
