# Adding an observable

Supply `HamiltonianModel` metadata, H and derivatives; the protocol has no fixed band count. Additional operators or second derivatives belong to the concrete adapter. Declare occupation/noncrossing assumptions and test operators independently.

Implement `RawObservable.evaluate_pointwise(model, state, config)` returning raw scalar labels with the leading sample shape of `state.k`, and `tensor_metadata()` declaring kernel, tensor, frequency/momentum limits, symmetrization, occupations, units, chemical potential, broadening/temperature and extraction. See the [Q1 adapter](../src/qgeom/benchmarks/q1_two_band/observable.py) and [DC specification](../src/qgeom/observables/dc_conductivity.py). Do not import geometry, candidate libraries, learned functions or a final response identity into the backend.

The public workflow uses actual implemented APIs:

```python
from qgeom.discovery.pipeline import (
    build_discovery_dataset, fit_smooth_coefficients, verify_on_new_models,
)
from qgeom.discovery.tomography import tomograph_coefficients
from qgeom.discovery.dependency import select_dependencies
from qgeom.results.formula import FormulaResult
from qgeom.validation.freeze import VerificationFreeze

# Supply the named experimental inputs explicitly; there are no hidden defaults.
dataset = build_discovery_dataset(model, observable, grammar, states, config)
# Group equal spectra and diverse structures explicitly before reshaping.
coeffs = tomograph_coefficients(y_grouped, G_grouped, spectral_coordinates,
                               group_ids, conditioning_policy)
if not coeffs.accepted:
    raise RuntimeError(coeffs.checks)  # save failed checks before stopping
deps = select_dependencies(coordinates, named_coefficients, candidate_subsets,
                           split_ids, dependency_config)
if deps.model is None:
    raise RuntimeError(deps.diagnostics)
functions = fit_smooth_coefficients(coordinates, named_coefficients,
                                   deps.dependencies, split_ids, learner_configs)
if functions['model'] is None:
    raise RuntimeError(functions['diagnostics'])
result = FormulaResult(grammar.names, functions['model'], deps.dependencies,
                       validation_metrics, provenance)
freeze = VerificationFreeze.create(result, reserved_ids, historical_exposed_ids)
result = verify_on_new_models(result, reserved_ids, raw_dataset_factory,
                             freeze, durable_exposure_sink)
```

For executable code with all inputs defined, use [synthetic_function_discovery.py](../examples/synthetic_function_discovery.py) and both benchmark `run.smoke` functions. Generic modules never import those benchmarks.

Required provenance: `model_config_hash`, `observable_definition`, `observable_hash`, `structure_list`, `structure_hash`, `spectral_coordinates`, `split_ids`, `tomography_hash`, `dependency_selection`, `learner_config`, `final_test_exposure`. Use canonical `validation.provenance.content_hash`. The dataset builder provides model/config, observable and structural hashes; combine these with measured tables and selection records. Verification metrics include each new model/config and coordinate hash.

Freeze thresholds and reservations before evaluating final labels. A passing adapter is software validation, not scientific acceptance or authorization to launch a new repository task.
