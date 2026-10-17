"""Read and audit frozen Q1 results; never solve, train, or overwrite evidence."""
from pathlib import Path
import ast
import hashlib
import importlib
import inspect
import json
import numpy as np

SELECTION_SHA256 = '8c04c93c1523cf8f651d6ea887e4efd66116d21ff2bf04a6a8b368fd8ceab4b4'


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def repository_root(root=None):
    candidates = [Path(root)] if root else [Path.cwd(), *Path(__file__).resolve().parents]
    for candidate in candidates:
        if (candidate/'workflow/outbox/Q1_2B_T005/SELECTION_FREEZE.json').is_file():
            return candidate.resolve()
    raise ValueError('Cannot locate the repository evidence. Supply --root PATH to its checkout.')


def summary(root=None):
    root = repository_root(root)
    out = root/'workflow/outbox'
    freeze = read(out/'Q1_2B_T005/SELECTION_FREEZE.json')
    beta = freeze['selected']['beta']
    result = {'project':'Two-band Q1_2B Kubo-to-geometry machine learning',
              'method':'LASSO support selection + ordinary least-squares refit',
              'neural_network':False, 'support':freeze['selected']['support'],
              'coefficients':beta, 'mesh':[256,256], 'models':{},
              'review_status':'T001-T005 scoped acceptance; T006 awaits scientific review',
              'exposure':'H1-H8 are exposed; they are not fresh tests for new tuning'}
    for case, rec in freeze['selected']['errors'].items():
        result['models'][case]={'split':'training' if case in ('H1','H2','H3','H4') else 'validation',
            'rows':65536,'relative_l2':rec['relative_l2']}
    for case in ('H7','H8'):
        rec = read(out/f'Q1_2B_T006/PRIMARY_{case}.json')
        result['models'][case]={'split':'frozen final test','rows':rec['rows'],
            'relative_l2':rec['error']['relative_l2']}
    return result


def relative_residual(stats, beta):
    """Recompute the full-grid residual from X^T X, X^T Re(y), and norms."""
    b = np.asarray(beta, dtype=float)
    g, v = np.asarray(stats['G']), np.asarray(stats['v'])
    imaginary = float(stats['imaginary_label_energy'])
    target_energy = float(stats['t']) + imaginary
    residual_energy = float(b @ g @ b - 2*b @ v + stats['t'] + imaginary)
    if target_energy <= 0 or residual_energy < -1e-12*target_energy:
        raise ValueError('Invalid saved sufficient statistics')
    return float(np.sqrt(max(0.0,residual_energy)/target_energy))


def verify(root=None):
    root = repository_root(root)
    out = root/'workflow/outbox'
    checks = []

    def require(ok, description):
        if not bool(ok):
            raise ValueError(description)
        checks.append(description)

    count = 0
    for packet in sorted(out.glob('Q1_2B_T[0-9][0-9][0-9]')):
        manifest = read(packet/'MANIFEST.json')
        for relative, info in manifest['files'].items():
            target = (packet/relative).resolve()
            require(target.is_relative_to(packet.resolve()),'Packet path contained: '+relative)
            require(target.is_file(),'Packet file present: '+relative)
            require(target.stat().st_size==info['bytes'] and digest(target)==info['sha256'],
                    'Packet bytes/hash match: '+packet.name+'/'+relative)
            count += 1

    freeze_path = out/'Q1_2B_T005/SELECTION_FREEZE.json'
    require(digest(freeze_path)==SELECTION_SHA256,'Original selection freeze SHA-256')
    freeze = read(freeze_path)
    beta = freeze['selected']['beta']
    require(freeze['selected']['support']==[0,3,7],'Frozen sparse support')
    require(np.flatnonzero(beta).tolist()==[0,3,7],'Exact zeros outside frozen support')
    result = summary(root)
    recomputed = {}
    for task in ('Q1_2B_T005','Q1_2B_T006'):
        stats = read(out/task/'sufficient_statistics.json')['per_model']
        for case, values in stats.items():
            actual = relative_residual(values,beta)
            expected = result['models'][case]['relative_l2']
            require(np.isclose(actual,expected,rtol=5e-6,atol=1e-10),'Full-grid sufficient-statistic residual: '+case)
            require(values['rows']==65536,'Frozen observation count: '+case)
            recomputed[case] = actual

    for case in ('H7','H8'):
        primary = read(out/f'Q1_2B_T006/PRIMARY_{case}.json')
        require(primary['beta']==beta,'Final test uses original coefficients: '+case)
        with np.load(out/f'Q1_2B_T006/witnesses/{case}_N256.npz',allow_pickle=False) as z:
            require(np.allclose(z['X_FD'] @ beta,z['prediction'],rtol=1e-13,atol=1e-15),
                    'Saved witness predictions: '+case)
        require(primary['error']['relative_l2']<.01,'Frozen 1% criterion: '+case)

    matched = []
    moves=read(root/'docs/framework_module_moves.json')
    def normalize_imports(tree):
        for node in ast.walk(tree):
            if isinstance(node,ast.ImportFrom) and node.level==1 and node.module:
                node.module=moves.get(node.module,'qgeom.'+node.module);node.level=0
        return ast.dump(tree,include_attributes=False)
    baseline_names=sorted({p.name for p in out.glob('Q1_2B_T[0-9][0-9][0-9]/executed_source/src/qgeom/q1*.py')})
    for name in baseline_names:
        source=root/'src/qgeom'/name
        candidates = list(out.glob('Q1_2B_T*/executed_source/src/qgeom/'+source.name))
        require(bool(candidates),'Executed snapshot exists: '+source.name)
        module=importlib.import_module('qgeom.'+source.stem)
        # Imports and module paths may move; compare numerical definitions to a
        # complete executed baseline version, resolving compatibility reexports.
        def definitions_match(old):
            for node in ast.parse(old.read_text(encoding='utf-8')).body:
                if isinstance(node,(ast.FunctionDef,ast.ClassDef)):
                    obj=getattr(module,node.name,None)
                    if obj is None: return False
                    current=ast.parse(inspect.getsource(obj)).body[0]
                    if normalize_imports(current)!=normalize_imports(node): return False
            return True
        require(any(definitions_match(old) for old in candidates),'Scientific definitions unchanged: '+source.name)
        matched.append(source.name)

    for file,name in [('physics.py','periodic_grid'),('geometry.py','occupied_projector')]:
        current = ast.parse(inspect.getsource(getattr(importlib.import_module('qgeom.'+file[:-3]),name)))
        old = ast.parse((out/'Q1_2B_T006/executed_source/src/qgeom'/file).read_text())
        select = lambda tree: ast.dump(next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name),include_attributes=False)
        require(select(current)==select(old),'Shared numerical function unchanged: '+name)

    state = read(root/'workflow/state.json')
    require(state['branches']['Q1_2B']['final_test_exposure']['status']=='EXPOSED','Final tests remain exposed')
    require(result['neural_network'] is False,'Frozen Q1 baseline identity is sparse regression')
    require((root/'workflow/budget_ledger.csv').read_bytes().startswith((out/'Q1_2B_T006/budget_ledger_after.csv').read_bytes()),
            'Original scientific ledger remains an immutable prefix')
    return {'status':'PASS','checked_packet_files':count,'checks':len(checks),
            'unchanged_scientific_modules':matched,'recomputed_relative_l2':recomputed,
            'physics_solves':0,'fits':0,'evidence_writes':0,'review_status':result['review_status']}
