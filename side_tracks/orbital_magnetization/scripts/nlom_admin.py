"""Task-specific I/O, provenance and Git records; never computes scientific labels."""
from pathlib import Path
import ast
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from prepare_nlom import ROOT, WORK, INBOX, TASK, digest, save, git

def activate():
    statepath=ROOT/'workflow/state.json'
    state=json.loads(statepath.read_text(encoding='utf-8'))
    if TASK in state['per_task_consumption']: raise RuntimeError('Already activated; reuse evidence')
    for row in json.loads((INBOX/'MANIFEST_SHA256.json').read_text(encoding='utf-8'))['files']:
        p=INBOX/row['path']
        assert digest(p)==row['sha256'] and p.stat().st_size==row['bytes'], row['path']
    state['authorized_task_ids'].append(TASK)
    state['active_task_id']=TASK;state['state_version']+=1;state['scientific_status']='IMPLEMENTING'
    state['per_task_consumption'][TASK]=dict(numerical_subprocess_seconds=0.,task_limit_seconds=200,
        command_limit_seconds=45,phase_seconds={'A':0.,'B':0.},phase_limits={'A':30,'B':170},
        repair_cycles_consumed=0,repair_cycles_limit=2,status='IMPLEMENTING',test_commands=0)
    state['current_nlom_task']=dict(task_id=TASK,version='1.0',phase='A',handoff_sha256=
        json.loads((WORK/'handoff_identity.json').read_text())['zip_sha256'],
        starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
        instructions='Preserve baseline, then only fixed finite-sample calibration; local commits, no push.',
        information_regime='construction_informed_no_final_geometric_answer',accepted_by_advisor=False)
    save(statepath,state)
    seed=json.loads((INBOX/'BASELINE_REGISTER.json').read_text(encoding='utf-8'))
    docs=['docs/FINAL_TEST_REPORT.md','docs/MITSCHERLING_DC.md','docs/OPTICAL_SYMBOLIC_DISCOVERY.md',
          'docs/XIANG_FINITE_FREQUENCY.md','docs/ULRICH_NLHE_NEW_GEOMETRY.md',
          'workflow/outbox/QCNM_SEMI_T001R/report.md','docs/research/nonlinear_orbital_magnetization_scope.md']
    # Resolve missing names from actual matching report inventories, without inferring acceptance.
    reports=['Q1_2B_T006','MITS_DC_T003R3','OPTICAL_SYMBOLIC_T001','XIANG_FF_T001','ULRICH_NLHE_T009','QCNM_SEMI_T001R',None]
    for item,doc,report in zip(seed['benchmarks'],docs,reports):
        item['handoff_asserted_status']=item.pop('status')
        reviews=list((ROOT/'workflow').rglob(Path(item['source']).name)) if item['source']!='this_handoff' else []
        item['original_review_found_locally']=[p.relative_to(ROOT).as_posix() for p in reviews]
        item['acceptance_provenance']='Supplied handoff seed; no new local acceptance decision'
        candidates=[ROOT/doc]
        if report:candidates += [ROOT/'workflow/outbox'/report/'report.md',ROOT/'workflow/outbox'/report/'REPORT.md']
        item['local_evidence']={p.relative_to(ROOT).as_posix():digest(p) for p in candidates if p.is_file()}
        item['review_note']='Original review missing locally' if not reviews else 'Original review located; acceptance assertions remain attributed'
    seed['status']='live_evidence_index_with_attributed_acceptance';save(ROOT/'configs/benchmarks/registry.json',seed)
    shutil.copyfile(INBOX/'CALIBRATION_DESIGN.json',ROOT/'configs'/f'{TASK}.json')
    modules=['core/model.py','core/bands.py','observables/base.py','observables/liouville.py',
       'observables/harmonics.py','validation/provenance.py','validation/freeze.py',
       'discovery/tomography.py','discovery/pipeline.py','discovery/factored_reconstruction.py','geometry/projectors.py']
    api={}
    for name in modules:
        p=ROOT/'src/qgeom'/name
        tree=ast.parse(p.read_text(encoding='utf-8'))
        api[name]=dict(sha256=digest(p),top_level_public=[n.name for n in tree.body
                 if isinstance(n,(ast.FunctionDef,ast.ClassDef)) and not n.name.startswith('_')])
    save(WORK/'LIVE_API_INVENTORY.json',api)
    (ROOT/'AGENTS.md').write_text('## Authorized QGEOM_BASELINE_NLOM_T001\n\n'
        'The user supplied the v1.0 baseline and quantum orbital-moment handoff.\n'
        'Only this task is active: Phase A local preservation and baseline tag, then\n'
        'Phase B the fixed finite-sample calibration on a separate research branch.\n'
        'Use the accounted runner with --phase A/B: 200 seconds total, A<=30, B<=170,\n'
        '45 per command, within the unchanged 1200-second cumulative ceiling.\n'
        'Starting consumption 919.1256719002105 seconds. CPU two threads, one worker,\n'
        'at most two diagnosed repairs. Preserve failures, source/evidence and old\n'
        'zero-frequency guards. No agents, installs, fits, historical reruns, bulk\n'
        'extension, push or merge. Local scoped commits/tag are authorized.\n'
        'Read workflow/inbox/QGEOM_BASELINE_NLOM_T001 and current_nlom_task.\n\n'+
        (ROOT/'AGENTS.md').read_text(encoding='utf-8'),encoding='utf-8')
    with (ROOT/'docs/architecture.md').open('a',encoding='utf-8') as f:
        f.write('\n## Consolidated baseline and finite samples\n\n'
          'The [benchmark registry](status/validated_benchmarks.md) distinguishes actual\n'
          'numerical evidence, attributed online review and outstanding limitations.\n'
          'Ulrich now has a factored spectral candidate verified on the reserved spectra\n'
          'and two new geometry families; the earlier stabilized-solver failure remains.\n'
          'This does not promote fitted constants to exact mathematics.\n\n'
          'The [orbital-moment research branch](research/nonlinear_orbital_magnetization_scope.md)\n'
          'uses physical positions in a finite open Hilbert space. Its representation\n'
          'is finite_sample_total, separate from RawObservable.evaluate_pointwise.\n'
          'No finite-site label is passed through the pointwise discovery stack.\n')
    print('Activated with unchanged cumulative budget')

def preservation(name):
    with gzip.open(WORK/'protected_before.json.gz','rt',encoding='utf-8') as f: before=json.load(f)
    changes=[p for p,h in before.items() if not (ROOT/p).is_file() or digest(ROOT/p)!=h]
    save(WORK/f'preservation_{name}.json',dict(protected_files=len(before),changed=changes,
           passed=not changes,checked_utc=datetime.now(timezone.utc).isoformat()))
    if changes: raise RuntimeError('Protected bytes changed: '+repr(changes))
    print('Protected bytes unchanged:',len(before))

def baseline():
    result=json.loads((WORK/'A-baseline-smoke/result.json').read_text())
    assert result['status']=='PASSED'
    assert json.loads((WORK/'preservation_phase_A.json').read_text())['passed']
    head=git('rev-parse','HEAD').strip()
    name='baseline-ulrich-t009-validated'
    subprocess.run(['git','tag','-a',name,'-m','Preserved numerical baseline through Ulrich T009; limits in benchmark registry',head],cwd=ROOT,check=True)
    save(WORK/'BASELINE_FREEZE.json',dict(commit=head,branch=git('branch','--show-current').strip(),
        tag=name,tag_object=git('rev-parse',name).strip(),created_utc=datetime.now(timezone.utc).isoformat(),
        protected_manifest_sha256=digest(WORK/'protected_before.json.gz'),
        registry_sha256=digest(ROOT/'configs/benchmarks/registry.json'),smoke_result=result,
        old_reviews='Acceptance attributed in registry; not a new adjudication'))
    subprocess.run(['git','switch','-c','research/nonlinear-orbital-magnetization',head],cwd=ROOT,check=True)
    p=ROOT/'workflow/state.json';s=json.loads(p.read_text(encoding='utf-8'))
    s['current_nlom_task'].update(phase='B',baseline_commit=head,baseline_tag=name,
                                  research_branch='research/nonlinear-orbital-magnetization')
    save(p,s)
    print(head)

def construction():
    sys.path.insert(0,str(ROOT/'src'))
    from qgeom.validation.freeze import freeze_record
    paths=[p for p in (ROOT/'src').rglob('*.py')]
    paths += [ROOT/'tests/test_nlom_construction.py',ROOT/'examples/finite_orbital_moment.py',
              ROOT/'scripts/run_framework_checks.py',ROOT/'configs'/f'{TASK}.json']
    paths += list((ROOT/'docs/research/nlom').glob('*.md'))
    hashes={p.relative_to(ROOT).as_posix():digest(p) for p in paths}
    for rel in hashes:
        target=WORK/'source_frozen'/rel;target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/rel,target)
    freeze_record(WORK/'CONSTRUCTION_FREEZE.json',dict(created_utc=datetime.now(timezone.utc).isoformat(),
        git_commit=git('rev-parse','HEAD').strip(),source_sha256=hashes,
        configuration_sha256=digest(ROOT/'configs'/f'{TASK}.json'),
        gate_document_sha256=digest(INBOX/'VALIDATION_AND_STOP_GATES.md'),
        microscopic_source_sha256=digest(INBOX/'MICROSCOPIC_CONSTRUCTION.md'),
        information_regime='construction_informed_no_final_geometric_answer',
        metadata=dict(representation_kind='finite_sample_total',coupling='embedded_straight_bond_peierls_plus_length_gauge',
           response_order=2,output_frequency=0,input_frequencies=['+omega','-omega'],signed_charge=-1,hbar=1,
           preparation='adiabatically_continued_gapped_occupied_projector',regulator='clean_off_resonant',
           field_amplitude_convention='laboratory E0; Vplus includes 1/2; no density factorial',
           filling='all E below 0',magnetic_origin='centered cells plus explicit orbital embedding',
           included_contact_terms='both electric orderings; electric and mixed contact vertices vanish for this source',
           excluded=['spin','atomic_orbital_moment','bulk_claim','geometry_discovery']),
        stages=['synthetic controls','prepare two models/operator controls and 24-case freeze',
                '24 perturbative responses plus prescribed origin/basis controls; prediction freeze',
                '36 fixed finite-field Floquet solves; no answer-informed assignment','saved-evidence example']))
    print('Construction/source/configuration freeze written before controls and production')

if __name__=='__main__':
    action=sys.argv[1]
    if action=='activate':activate()
    elif action=='baseline':baseline()
    elif action=='construction':construction()
    elif action=='preservation':preservation(sys.argv[2])
    else:raise ValueError(action)
