"""Check actual example scripts from a Git-only export, with no research reruns.

Locally invoke through run_framework_checks.py. All five demos run once in one
worker; the other two entry points only inspect already exposed saved evidence.
"""
import argparse
import contextlib
import io
import json
import os
from pathlib import Path
import runpy
import sys
import traceback


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    sys.path.insert(0, str(root / 'src'))
    import qgeom
    if not Path(qgeom.__file__).resolve().is_relative_to(root):
        raise RuntimeError('Examples must import the exported source')
    if (root / 'workflow/work/MITS_DC_T001/scientific_state.json').exists():
        raise RuntimeError('Clean publication check must not use local scientific caches')
    examples = {
        'q1': 'examples/q1_two_band.py',
        'dc': 'examples/mitscherling_dc.py',
        'sparse': 'examples/sparse_coefficients.py',
        'function': 'examples/synthetic_function_discovery.py',
        'rational': 'examples/rational_coefficients.py',
        'finite_orbital_evidence': 'examples/finite_orbital_moment.py',
        'saved_dc_formula': 'examples/mitscherling_dc_metric/run.py',
    }
    results = {}
    for name, relative in examples.items():
        output = io.StringIO()
        try:
            with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
                try:
                    runpy.run_path(str(root / relative), run_name='__main__')
                except SystemExit as exc:
                    if exc.code not in (0, None):
                        raise RuntimeError(f'Example exited with {exc.code}') from exc
            if name == 'saved_dc_formula':
                metrics = json.loads((root / 'workflow/outbox/MITS_DC_T001/metrics.json').read_text(encoding='utf-8'))
                expected = metrics['regression']['claim'] + '\n' + metrics['regression']['formula'] + '\n'
                if output.getvalue() != expected:
                    raise AssertionError('Saved DC formula differs from archived metrics')
                details = dict(new_calculation=False, claim=metrics['regression']['claim'])
            elif name == 'finite_orbital_evidence':
                details = json.loads(output.getvalue())
                if (details['status'] != 'PASS' or details['new_calculation'] is not False
                        or details['saved_case_count'] != 24
                        or details['evidence_status'] != 'INCONCLUSIVE_ZERO_SIGNAL'):
                    raise AssertionError('Original finite-sample evidence status changed')
            else:
                details = json.loads(output.getvalue())[name]
                if details['status'] != 'PASS':
                    raise AssertionError('Demo did not pass its own checks')
            results[name] = dict(status='PASS', script=relative, details=details, stdout=output.getvalue())
        except Exception:
            results[name] = dict(status='FAIL', script=relative, stdout=output.getvalue(),
                                 traceback=traceback.format_exc())
            break
    passed = len(results) == len(examples) and all(r['status'] == 'PASS' for r in results.values())
    import numpy
    import scipy
    record = dict(status='PASS' if passed else 'FAIL', checkout=str(root),
                  examples=results, expected_entry_points=len(examples),
                  registered_demos=5, saved_evidence_readers=2,
                  historical_experiments_run=0, experimental_stabilized_solver_runs=0,
                  versions=dict(python=sys.version, numpy=numpy.__version__, scipy=scipy.__version__))
    output_dir = os.environ.get('QGEOM_OUTPUT_DIR')
    if output_dir:
        (Path(output_dir) / 'example_checks.json').write_text(json.dumps(record, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(record, indent=2))
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
