"""Small deterministic examples; no archived experiment or reserved data is opened.

Each example asserts its own success conditions and returns a JSON-ready summary.
Use ``python -m qgeom demo all`` from an installed package or source checkout.
"""
import numpy as np


def function_discovery():
    """Return the measured table, selection, formula, coordinates and targets."""
    from qgeom.discovery.tomography import tomograph_coefficients
    from qgeom.discovery.dependency import select_dependencies
    from qgeom.discovery.pipeline import fit_smooth_coefficients
    from qgeom.results.formula import FormulaResult
    from qgeom.validation.provenance import content_hash
    # Training includes support boundaries; validation is strictly interlaced.
    train=np.linspace(-1,1,9);validation=(train[:-1]+train[1:])/2
    a,b=np.meshgrid(train,train,indexing='ij');c,d=np.meshgrid(validation,validation,indexing='ij')
    coords=dict(x=np.r_[a.ravel(),c.ravel()],y=np.r_[b.ravel(),d.ravel()])
    values=2+.3*np.arcsinh(coords['x']/.18)
    design=np.broadcast_to(np.array([1.,2.,3.,4.])[None,:,None],(len(values),4,1)).copy()
    raw=design[...,0]*values[:,None]
    tomography=tomograph_coefficients(raw,design,coords,list(range(len(values))),
        dict(subsets=[[0,1],[2,3]],max_condition=30,max_residual=1e-10,max_subset_discrepancy=1e-8))
    measured={'amplitude':tomography.coefficients[:,0]}
    splits=dict(train=list(range(81)),validation=list(range(81,len(values))),final=[])
    config=dict(coefficient_names=['amplitude'],spectral_names=['x','y'],class_names=['constant','x','y','xy'],max_candidates=4,
        basis=dict(univariate_n_basis=6,full_2d_n_basis=[6,6],degree=3),domains=dict(x=[-1,1],y=[-1,1]),
        warp=dict(scale=.18),lambda_s=[0],max_retained_condition=1e5,solver=dict(tolerance=1e-10),
        near_zero_absolute_rms_max=1e-8,validation_relative_l2_max=1e-8)
    dependencies=select_dependencies(coords,measured,[(),('x',),('y',),('x','y')],splits,config)
    if dependencies.model is None: raise RuntimeError(dependencies.diagnostics)
    learner=dict(domains=dict(x=[-1,1],y=[-1,1]),warp_scale=.18,degree=3,counts=[6],lambda_s=[0],tau=1e-6,
                 max_condition=1e5,validation_relative_max=1e-8,validation_q95_max=1e-8)
    fit=fit_smooth_coefficients(coords,measured,dependencies.dependencies,splits,{'amplitude':learner})
    if fit['model'] is None: raise RuntimeError(fit['diagnostics'])
    provenance=dict(model_config_hash=content_hash({'fixture':'synthetic_linear_warped','config':config}),
        observable_definition={'definition':'G times synthetic amplitude; not physical evidence'},observable_hash=content_hash(raw),
        structure_list=['synthetic_channel'],structure_hash=content_hash(['synthetic_channel']),
        spectral_coordinates=coords,split_ids=splits,tomography_hash=content_hash(tomography.to_dict()),
        dependency_selection=dependencies.to_dict(),learner_config=learner,final_test_exposure=[])
    formula=FormulaResult(['synthetic_channel'],fit['model'],dependencies.dependencies,
        {'amplitude':fit['diagnostics']['amplitude']['selected']},provenance)
    return tomography,dependencies,formula,coords,measured


def q1_example():
    """Build independent labels and structures on a tiny 8 x 8 grid."""
    from qgeom.benchmarks.q1_two_band.run import smoke

    data = smoke()
    if data.raw_labels.shape != (64,) or data.structure_matrix.shape != (64, 4):
        raise RuntimeError('Unexpected Q1 example dimensions')
    return dict(status='PASS', rows=64, channels=4,
                coordinates=list(data.spectral_coordinates),
                scope='Dataset construction only; the archived Q1 fit uses its fixed 12-term library')


def dc_example():
    """Measure three local coefficients using two spectra and eight jets each."""
    from qgeom.benchmarks.mitscherling_dc.run import smoke

    data, result = smoke()
    if not result.accepted:
        raise RuntimeError('DC example tomography failed: ' + str(result.checks))
    return dict(status='PASS', rows=len(data.raw_labels), coefficients=result.coefficients.tolist(),
                maximum_reconstruction_error=max(c['reconstruction_relative_l2'] for c in result.checks),
                scope='Local API example; no Brillouin-zone integration or new physical discovery')


def sparse_example():
    """Select three terms from five supplied candidates, then refit by OLS."""
    from types import SimpleNamespace
    from qgeom.discovery.sparse_baseline import discover_formula

    rng = np.random.default_rng(2718)
    def block(rows):
        x, y = rng.uniform(-1, 1, (2, rows))
        return dict(X=np.column_stack((np.ones(rows), x, y, x*x, x*y)),
                    y=2 + .5*x - .75*y)
    options = dict(ridge=dict(relative_penalties=[0., 1e-6]), lasso_points=12, lasso_decades=3,
                   lasso=dict(kkt_normalized_tolerance=1e-10, max_sweeps=20000, polish_every=20),
                   selection=dict(response_relative_limit=1e-9, tie_tolerance=1e-10))
    result = discover_formula({'train': block(80)}, {'validation': block(40)},
                              SimpleNamespace(names=['1', 'x', 'y', 'x*x', 'x*y']), options)
    selected = result['selected']
    if selected is None or selected['support'] != [0, 1, 2] or selected['validation_aggregate'] > 1e-9:
        raise RuntimeError('Sparse example did not recover its three synthetic terms')
    return dict(status='PASS', support=selected['support'], coefficients=selected['beta'],
                validation_relative_l2=selected['validation_aggregate'], formula=result['formula'],
                scope='Synthetic candidate-library recovery, separate from the frozen Q1 experiment')


def function_example():
    """Tomograph, select the input dependency, fit, serialize and predict."""
    from qgeom.results.formula import FormulaResult
    import json

    tomography, dependencies, formula, coordinates, measured = function_discovery()
    if not tomography.accepted or dependencies.dependencies != {'amplitude': ['x']}:
        raise RuntimeError('Synthetic tomography or dependency selection failed')
    prediction = formula.predict(coordinates, np.ones((len(coordinates['x']), 1)))
    expected = measured['amplitude']
    error = float(np.linalg.norm(prediction - expected) / np.linalg.norm(expected))
    if error > 1e-10:
        raise RuntimeError(f'Smooth example prediction error: {error}')
    # Exercise JSON data without writing or exposing an experiment artifact.
    from qgeom.discovery.smooth_coeff import ContinuousCoefficientModel
    payload = json.loads(json.dumps(formula.to_dict()))
    payload['coefficient_functions'] = ContinuousCoefficientModel(**payload.pop('model'))
    restored = FormulaResult(**payload)
    if not np.array_equal(restored.predict(coordinates, np.ones((len(expected), 1))), prediction):
        raise RuntimeError('Smooth formula JSON roundtrip changed predictions')
    return dict(status='PASS', dependency=dependencies.dependencies, relative_l2=error,
                serialization='PASS', formula_status=formula.status,
                scope='Synthetic smooth coefficient learning; no claim of an analytical identity')


def rational_example():
    """Recover a scalar rational function from samples with the monomial backend."""
    import json
    from qgeom.discovery.rational_reconstruction import fit_rational, predict_rational
    from qgeom.validation.symbolic_validation import coefficient_metrics, pole_screen

    axis = np.linspace(-.8, .8, 9)
    def grid(nodes):
        x, y = np.meshgrid(nodes, nodes, indexing='ij')
        return dict(x=x.ravel(), y=y.ravel())
    def target(c):
        x, y = c['x'], c['y']
        return (1.7 + .3*x - .2*y + .4*x*y) / (2 + .2*x*x + .3*y)
    train, development = grid(axis), grid((axis[:-1] + axis[1:])/2)
    model = fit_rational(train, target(train), 2, 2)
    prediction, denominator, scale = predict_rational(model, development)
    metrics = coefficient_metrics(prediction, target(development), model['train_rms'])
    screen = pole_screen(denominator, scale)
    restored = json.loads(json.dumps(model))
    if not np.array_equal(prediction, predict_rational(restored, development)[0]):
        raise RuntimeError('Rational JSON roundtrip changed predictions')
    if metrics['relative_l2'] > 1e-10 or not screen['passed']:
        raise RuntimeError('Rational example failed its accuracy or denominator check')
    return dict(status='PASS', backend='monomial', degrees=[2, 2],
                development_relative_l2=metrics['relative_l2'], numerical_pole_screen=screen['passed'],
                serialization='PASS', scope='Synthetic numerical recovery; experimental stabilized backend is not used')


EXAMPLES = {'q1': q1_example, 'dc': dc_example, 'sparse': sparse_example,
            'function': function_example, 'rational': rational_example}


def run_examples(name='all'):
    """Run the requested bounded example and fail visibly on a violated check."""
    if name != 'all' and name not in EXAMPLES:
        raise ValueError('Unknown example: ' + name)
    names = list(EXAMPLES) if name == 'all' else [name]
    return {key: EXAMPLES[key]() for key in names}
