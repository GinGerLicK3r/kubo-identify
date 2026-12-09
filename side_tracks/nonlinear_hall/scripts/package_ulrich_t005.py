"""Administrative T005 packaging from saved evidence; no numerical reruns."""
import ast
import csv
from datetime import datetime, timezone
import difflib
import hashlib
import json
from pathlib import Path
import shutil
import struct
import subprocess
import zipfile
from package_ulrich_t004 import read, sha, save, copy, rows, git, table, npz_headers

ROOT=Path(__file__).resolve().parents[1]
TASK='ULRICH_NLHE_T005'
WORK=ROOT/'workflow/work'/TASK
OUT=ROOT/'workflow/outbox'/TASK
PRIMARY='richardson_from_T004'


def read_saved_float_array(path,key):
    """Read float64 serialization for reports, without importing numerical code."""
    with zipfile.ZipFile(path) as z:
        with z.open(key+'.npy') as f:
            assert f.read(6)==b'\x93NUMPY'
            version=tuple(f.read(2));width=2 if version==(1,0) else 4
            length=struct.unpack('<H' if width==2 else '<I',f.read(width))[0]
            header=ast.literal_eval(f.read(length).decode('latin1'))
            assert header['descr']=='<f8' and not header['fortran_order']
            data=f.read();values=list(struct.unpack('<'+'d'*(len(data)//8),data))
            return header['shape'],values


def main():
    archive=OUT.parent/(TASK+'_return.zip')
    assert not OUT.exists() and not archive.exists()
    m=read(WORK/'metrics.json');status=m['status']
    assert status=='RESPONSE_SPAN_SUPPORTED'
    assert m['validation_complete'] and m['primary_calibration_passed'] and m['transfer_passed']
    assert (m['production_probes'],m['raw_component_evaluations'],m['eigenbasis_component_checks'],m['coefficient_solves'],m['synthetic_raw_checks'])==(192,1152,54,27,2)
    assert len(m['checks'])==83 and sum(c['passed'] for c in m['checks'])==82
    assert [c['name'] for c in m['checks'] if not c['passed']]==['focused_tests']
    assert m['tests']['previous_successes_reused']==6 and m['tests']['run']==1 and m['tests']['errors']==0
    preserved={}
    for name in ('protected_evidence.json','prior_source_hashes.json'):
        hashes=read(WORK/name)
        for path,digest in hashes.items():assert sha(ROOT/path)==digest,path
        preserved[name]=len(hashes)
    original=read(WORK/'source_manifest.json')
    repair=read(WORK/'REPAIR_01_FREEZE.json')['payload']
    effective={**original,**repair['repaired_source_hashes']}
    for path,digest in effective.items():assert sha(ROOT/path)==digest,path
    for path,digest in original.items():assert sha(WORK/'executed_source'/path)==digest,path
    assert sha(WORK/'T005_DESIGN_FREEZE.json')==repair['original_design_sha256']
    assert sha(WORK/'source_manifest.json')==repair['original_source_manifest_sha256']
    frozen=read(WORK/'T005_COEFFICIENT_FREEZE.json')['payload']
    assert frozen['source_hashes']==effective
    for path,digest in frozen['calibration_data_hashes'].items():assert sha(WORK/path)==digest,path
    plan=read(WORK/'PLAN.json')
    for path,digest in plan['input_hashes'].items():assert sha(ROOT/path)==digest,path
    before=read(WORK/'before/workflow/state.json');state=read(ROOT/'workflow/state.json')
    for key,value in before['per_task_consumption'].items():assert state['per_task_consumption'][key]==value,key
    for key in ('current_ulrich_bz_task','current_ulrich_identifiability_task'):
        assert state[key]==before[key],key
    ledger=(ROOT/'workflow/budget_ledger.csv').read_bytes();old=(WORK/'before/workflow/budget_ledger.csv').read_bytes()
    assert ledger.startswith(old)
    accounting=rows(ROOT/'workflow/budget_ledger.csv')
    assert {r['command_id'] for r in accounting if r['status']=='STARTED'}=={r['command_id'] for r in accounting if r['status']!='STARTED'}
    commands=[r for r in accounting if r['task_id']==TASK and r['status']!='STARTED']
    assert len(commands)==3
    seconds=sum(float(r['elapsed_seconds']) for r in commands)
    total=state['cumulative_numerical_subprocess_seconds']
    assert seconds==state['per_task_consumption'][TASK]['numerical_subprocess_seconds'] and seconds<=60 and total<=900
    assert abs(total-before['cumulative_numerical_subprocess_seconds']-seconds)<1e-9
    assert max(float(r['elapsed_seconds']) for r in commands)<=30
    assert git('rev-parse','HEAD')==read(WORK/'git_before.json')['head']
    calibration=rows(WORK/'calibration_gates.csv');primary=[r for r in calibration if r['primary_gate']=='True']
    transfer=rows(WORK/'tensor_transfer_errors.csv');transfer_primary=[r for r in transfer if r['primary_gate']=='True']
    validation=rows(WORK/'validation_errors.csv');validation_primary=[r for r in validation if r['primary_gate']=='True']
    rank=rows(WORK/'rank_conditioning.csv');rank_primary=[r for r in rank if r['primary_gate']=='True']
    raw_checks=rows(WORK/'raw_eigenbasis_diagnostics.csv')
    tensors=rows(WORK/'calibration_tensor_checks.csv')+rows(WORK/'validation_tensor_checks.csv')
    assert all(r['passed']=='True' for r in primary+transfer_primary+validation_primary+rank_primary+raw_checks+tensors)
    events=[json.loads(line) for line in (WORK/'events.jsonl').read_text(encoding='utf-8').splitlines()]
    position=lambda event:next(i for i,r in enumerate(events) if r['event']==event)
    validation_pos=next(i for i,r in enumerate(events) if r['event']=='raw_stage_opened' and r['stage']=='validation')
    assert position('design_frozen')<position('raw_stage_opened')<position('coefficients_frozen')<position('calibration_tensor_transfer_passed')<validation_pos
    raw_attempts=[r for r in events if r['event']=='raw_component_attempt']
    assert len(raw_attempts)==12 and sum(r['probes'] for r in raw_attempts)==1152
    assert len([r for r in events if r['event']=='eigenbasis_component_attempt'])==54
    assert sum(r['solves'] for r in events if r['event']=='tomography_attempt')==27

    summary=dict(task_id=TASK,version='1.0',status=status,unique_tests_passed=7,test_executions=8,
        initial_test_errors_preserved=1,repair_cycles_used=1,successful_prior_tests_reused=6,
        pipeline_records_passed=82,pipeline_records_failed_historical=1,
        primary_calibration_max_relative_L2=max(float(r['relative_L2']) for r in primary),
        primary_transfer_max_relative_L2=max(float(r['relative_L2']) for r in transfer_primary),
        primary_validation_max_relative_L2=max(float(r['relative_L2']) for r in validation_primary),
        primary_validation_max_absolute_RMS=max(float(r['absolute_RMS']) for r in validation_primary),
        primary_validation_max_absolute_residual=max(float(r['maximum_absolute']) for r in validation_primary),
        maximum_theta_subset_relative_discrepancy=max(float(r['theta_subset_relative_discrepancy']) for r in primary),
        maximum_scaling_roundtrip_relative=max(float(r['scaling_roundtrip_relative']) for r in primary),
        maximum_primary_common_scaled_condition=max(float(r['primary_calibration_scaled_condition']) for r in rank_primary),
        maximum_raw_diagnostic_relative_L2=max(float(r['relative_L2']) for r in raw_checks),
        maximum_raw_diagnostic_absolute=max(float(r['maximum_absolute']) for r in raw_checks),
        maximum_tensor_normalized_error=max(float(r['normalized']) for r in tensors),
        diagnostic_calibration_failures=sum(r['passed']=='False' for r in calibration),
        production_probes=192,calibration_probes=96,response_withheld_validation_probes=96,
        raw_component_evaluations=1152,eigenbasis_component_checks=54,coefficient_solves=27,synthetic_raw_checks=2,
        new_geometry_evaluations=0,new_BZ_integrations=0,spectral_function_learning=False,exact_formula=False,
        scientific_test_seconds=seconds,task_limit_seconds=60,scientific_commands=3,
        project_cumulative_seconds=total,project_ceiling_seconds=900,project_remaining_seconds=900-total,
        maximum_recorded_worker_RSS_bytes=max(int(r['peak_memory_bytes']) for r in commands),
        new_final_holdouts=[],T003_status_preserved='INCONCLUSIVE_INTEGRATED_SIGNAL',
        T004_status_preserved='UNDERDETERMINED_BASIS',next_task_authorized=False,github_push_performed=False)
    exposure=dict(task_id=TASK,geometry='192 T004 local jets previously exposed',
        spectral_anchors=[[-2.,1.5],[-.4,2.5],[-3.,.2]],gamma=.18,temperature=0.,chemical_potential=0.,
        calibration_local_indices=list(range(32)),response_withheld_local_indices=list(range(32,64)),
        calibration_subsets=[list(range(16)),list(range(16,32))],
        validation_role_at_opening='geometry-exposed response-withheld',
        current_role='all 192 local response probes exposed; not fresh tests after further tuning',
        validation_opened_only_after_coefficient_freeze_and_transfer=True,
        coefficient_updates_after_freeze=0,new_geometry_families=[],new_final_holdouts=[],next_task_authorized=False)
    OUT.mkdir()
    changes={}
    for key,value in [('active_task_id',TASK),('scientific_status',status),('latest_return_path',f'workflow/outbox/{TASK}/report.md')]:
        if state.get(key)!=value:changes[key]=dict(before=state.get(key),after=value)
        state[key]=value
    pointer=dict(utc=datetime.now(timezone.utc).isoformat(),reason='Complete bounded T005; preserve T003/T004 and stop for online review.',changes=changes)
    state['workflow_pointer_history'].append(pointer);state['state_version']+=1
    state['per_task_consumption'][TASK].update(status=status,remaining_seconds=60-seconds,
        tests_passed=7,initial_test_errors=1,repair_cycles_consumed=1,raw_component_evaluations=1152,
        eigenbasis_component_checks=54,coefficient_solves=27,stopped_for_review=True,
        return_path=f'workflow/outbox/{TASK}/report.md')
    state['current_ulrich_response_span_task'].update(status=status,completed_utc=pointer['utc'],
        scientific_seconds=seconds,scientific_commands=3,repair_cycles_used=1,
        return_path=f'workflow/outbox/{TASK}/report.md',packet_path=f'workflow/outbox/{TASK}_return.zip',
        design_sha256=sha(WORK/'T005_DESIGN_FREEZE.json'),coefficient_freeze_sha256=sha(WORK/'T005_COEFFICIENT_FREEZE.json'),summary=summary)
    state['ulrich_response_span_exposure_register']=exposure
    save(ROOT/'workflow/state.json',state)
    save(OUT/'summary_metrics.json',summary);save(OUT/'exposure_register.json',exposure)
    save(OUT/'pointer_reconciliation_final.json',pointer)
    save(OUT/'preservation_audit.json',dict(preserved_counts=preserved,all_old_scientific_sources_and_outputs_match=True,
        all_old_per_task_records_unchanged=True,T003_and_T004_current_fields_unchanged=True,
        original_source_snapshot_matches=True,effective_repaired_sources_match=True,
        original_design_freeze_unchanged=True,ledger_prefix_preserved=True,ledger_prefix_bytes=len(old),
        ledger_prefix_sha256=hashlib.sha256(old).hexdigest(),all_STARTED_events_reconciled=True,
        stage_order_verified=True,no_successful_raw_or_fit_repetition=True))

    primary_table=table(['Anchor (xi-, xi+)','Calibration y;xx rel. L2','Theta subset discrepancy','Calibration x;yy transfer rel. L2'],
        [[str(exposure['spectral_anchors'][i]),primary[i]['relative_L2'],primary[i]['theta_subset_relative_discrepancy'],transfer_primary[i]['relative_L2']] for i in range(3)])
    validation_table=table(['Anchor','Component','Raw RMS','Absolute RMS error','Relative L2','Maximum absolute error'],
        [[r['anchor'],r['component'],r['raw_signal_RMS'],r['absolute_RMS'],r['relative_L2'],r['maximum_absolute']] for r in validation_primary])
    rank_table=table(['Anchor / subset','Rank','Own-RMS condition','Primary-calibration-scale condition'],
        [[r['anchor']+' / '+r['subset'],r['rank'],r['own_RMS_condition'],r['primary_calibration_scaled_condition']] for r in rank_primary])
    diagnostic_table=table(['Backend','Anchor','Calibration relative L2','Theta subset discrepancy','Calibration gate'],
        [[r['backend'],r['anchor'],r['relative_L2'],r['theta_subset_relative_discrepancy'],r['passed']] for r in calibration])
    names=read(ROOT/'configs/ULRICH_NLHE_T005.json')['canonical_order']
    beta=frozen['beta']
    coefficient_table=table(['Canonical coordinate','Anchor 0 beta','Anchor 1 beta','Anchor 2 beta'],
        [[name]+[format(beta[s][i],'.17g') for s in range(3)] for i,name in enumerate(names)])
    coefficient_rows=[]
    for backend in (PRIMARY,'fine_h0.0005','coarse_h0.001'):
        shape,values=read_saved_float_array(WORK/(backend+'_coefficients.npz'),'beta');assert shape==(3,11)
        subshape,subvalues=read_saved_float_array(WORK/(backend+'_coefficients.npz'),'subset_beta');assert subshape==(3,2,11)
        for s in range(3):
            for subset,data,offset in [('full',values,s*11),('first',subvalues,(s*2)*11),('second',subvalues,(s*2+1)*11)]:
                for i,name in enumerate(names):coefficient_rows.append(dict(backend=backend,anchor=s,subset=subset,coordinate=name,beta=data[offset+i]))
    with (OUT/'coefficient_sequence_physical.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(coefficient_rows[0]));writer.writeheader();writer.writerows(coefficient_rows)
    report=f'''# ULRICH_NLHE_T005 v1.0 — Fixed-spectrum response-span return

**Scientific outcome: RESPONSE_SPAN_SUPPORTED.** At all three prescribed spectra,
the fixed canonical 11-coordinate representation passes the primary calibration,
calibration-subset stability, x;yy tensor transfer and response-withheld prediction
gates. Maximum response-withheld relative L2 error is
**{summary['primary_validation_max_relative_L2']:.12g}**, below 1e-8.
This supports local representation closure on these probes at Gamma=.18 and T=0.
It is not an exact formula, an energy-function discovery, a general spectral
extrapolation result, or a complete published nonlinear Hall conductivity.

## Inputs, review and preserved scope

The user forwarded the T004 review/T005 handoff and requested implementation.
Preflight found no previous T005 attempt and verified all required T004 data,
the entire 297-file T004 payload manifest, and required live source identities.
The T004 online acceptance is recorded additively as acceptance of its audit.
Its local UNDERDETERMINED_BASIS status and T003's INCONCLUSIVE_INTEGRATED_SIGNAL
status remain unchanged. All earlier per-task records and output bytes survive.

Exactly the existing 192 local jets and both cached full Hall-candidate tensors
were used. Spectra, in order: (-2,1.5), (-.4,2.5), (-3,.2), relative to mu=0.
Gamma=.18, T=0, q=0, e=hbar=kB=1 and provisional S8 unit-integral normalization
are unchanged. The original T004 19-to-11 map is algebraic canonicalization,
not response-based pruning. All 38 backend/column reconstruction checks passed.
The canonical order is `{', '.join(names)}`.

No new jet, geometry grid, neighboring-momentum evaluation, BZ integration,
temperature/frequency sweep or new spectral anchor was introduced. The raw
Green-function evaluator, tensor projector, geometry implementations and generic
tomography solver are unchanged. No published final geometric coefficients,
dipole decomposition, coefficient sign/support constraint or answer lookup was used.

## Frozen experiment and independent raw labels

T005_DESIGN_FREEZE.json was persisted before any production label. Per anchor,
indices 0..31 calibrate coefficients; 0..15 and 16..31 are the disjoint stability
subsets; 32..63 are geometry-exposed, response-withheld validation. The latter
are not untouched geometry-family tests. The input SHA256 identities, exact
indices, canonical map, feature policy, thresholds and resource limits are saved.
Design file SHA256: `{sha(WORK/'T005_DESIGN_FREEZE.json')}`.

Only H0,J,Hessian enter the raw path. It directly calls the accepted
NonlinearDCGreenFunction.evaluate at epsilon=0, mu=0 and Gamma=.18, retaining
the ordered matrix products, both source permutations and Hessian contact.
For each stage, the six independent components x;xx, x;xy, x;yy, y;xx, y;xy,
y;yy are assembled into the full input-symmetric tensor and passed through the
unchanged generic projector. No geometry or fitted coefficients enters that
evaluation. Every production/eigenbasis call is logged before execution.

At fixed calibration indices 0,15,31, all six components were compared with the
existing independent eigenbasis scalar-index-sum diagnostic: 54 comparisons,
maximum relative L2 {summary['maximum_raw_diagnostic_relative_L2']:.12g},
maximum absolute difference {summary['maximum_raw_diagnostic_absolute']:.12g}.
All pass relative <=1e-10 OR absolute <=1e-12. Full tensor input exchange,
projection reconstruction, Ohmic full symmetry, Hall idempotence, complementary
projection and cubic-power checks passed in both stages; maximum normalized
residual {summary['maximum_tensor_normalized_error']:.12g}. The copied mixed
input slots enforce assembly symmetry; the two independent synthetic raw input
exchange calls also passed. No independent raw call is hidden in that copying.

## Primary features, scaling and coefficient fits

The predeclared primary backend is Richardson-from-T004:
Phi_R=(4 Phi_0.0005-Phi_0.001)/3, applied to full cached tensors before component
selection. Smooth central differences motivate cancellation of the leading h^2
term and estimated O(h^4) truncation. These two steps alone do not empirically
prove fourth-order convergence or exact geometry; cancellation and roundoff
warnings are explicit in feature_resolution_policy.json.

For each anchor, d is the column RMS of the 32 primary y;xx calibration rows;
b is their raw target RMS. There is no centering. Z=Phi/d and t=y/b enter the
existing tomograph_coefficients engine. Physical beta=b*theta/d. The same d,b
are used for both unextrapolated diagnostic backends and every later prediction.
All calibration signals exceed 1e-10; the smallest b is
{min(float(r['raw_signal_RMS']) for r in primary):.12g}. Maximum scaling roundtrip
relative error is {summary['maximum_scaling_roundtrip_relative']:.12g}, below 1e-12.

Exactly 27 small least-squares solves were executed: three spectra times three
backends times full/first-half/second-half calibration fits. There is no full-64
fit, no validation-label use in a solve, no regularization or support selection,
and no second coefficient vector fitted to x;yy. All original-unit full and
subset coefficients are retained, including very small and nonzero values.

Primary calibration and subset rank at relative singular threshold 1e-10:

{rank_table}

Both per-subset RMS conditioning and the actual common calibration-coordinate
conditioning are shown; they are different definitions. All primary ranks are
11 and all conditions are below 100. Full raw/scaled spectra and column maps
are retained in rank_details.json. Validation-feature rank was optional and
was not separately evaluated; it did not alter the split.

{primary_table}

The primary residual limit is 1e-8; normalized-theta subset discrepancy limit
is 1e-6. All primary gates passed before the coefficient freeze. Restored beta
values below use 17 significant digits for display; the full binary values,
scales, normalized theta and subset values are in the packet. No coefficient
was snapped to zero, a simple fraction, a sign or a published constant.

{coefficient_table}

coefficient_sequence_physical.csv contains the full coarse/fine/Richardson
sequence and both subset fits. Each value is an empirically identified local
coefficient at one spectrum, not a learned spectral function.

## Coefficient freeze, transfer and withheld responses

T005_COEFFICIENT_FREEZE.json binds the exact primary beta/theta/scales, calibration
data, source identities and original design before x;yy transfer was assessed.
File SHA256: `{sha(WORK/'T005_COEFFICIENT_FREEZE.json')}`.
The same primary vector predicts calibration x;yy with maximum relative L2
{summary['primary_transfer_max_relative_L2']:.12g}. Only after that pass were
the six raw components for the 96 response-withheld jets generated.

All six anchor/component validation blocks pass, using unchanged primary beta:

{validation_table}

Every block follows the relative-nonzero branch (raw RMS>1e-10). The alternative
absolute RMS<=1e-12 criterion was not used for any primary block. Predictions,
truth, residuals, raw/Hall/Ohmic tensors and indices are saved for every opened
stage. The raw data are now exposed and cannot serve as fresh responses after
future tuning. No coefficient update or whole-bank refit followed validation.

## Diagnostic failures and derivative sensitivity

Both original finite-step fits were run only as prescribed resolution diagnostics:

{diagnostic_table}

All six unextrapolated calibration fits miss the 1e-8 residual target; the
coarse anchor-0 subset discrepancy also exceeds 1e-6. These failures are
preserved. The primary backend was chosen before labels and was never replaced
by a backend selected using validation performance.

Applying frozen primary coefficients to fine-step instead of primary features
changes validation predictions by relative-to-signal amounts 2.56256e-8 to
1.60540e-7 (all six blocks; exact values are in validation_derivative_sensitivity.csv).
These changes exceed the primary residuals. Together with the primary pass this
supports the usefulness of the predetermined derivative-error control, while
not supplying a rigorous continuum error bound. Per-step transfer/validation
errors, subset residuals and all actual nonpassing diagnostics are included.
No extra derivative step or analytic geometry calculation was attempted.

## One diagnosed implementation repair, fully preserved

The initial seven-test command had six passes and one error: Windows denied
access to the default temporary directory used by the freeze-mutation test.
It stopped before production labels, fits or eigenbasis controls. Its FAILED
scientific/test record, STOP, traceback, metrics and exact original source
remain under repair_01 and execution/span-calibration-01. The process returned
normally after recording that STOP, so the append-only runner ledger correctly
records process PASSED; this does not erase the test failure.

The ticket's single repair allowance moved that fixture into the accounted
workspace output and added explicit repair-source identity handling. The
original design and source snapshot remain immutable. REPAIR_01_FREEZE.json
prospectively records the two changed files and rationale. Only the failed test
was rerun; all six passing tests, including both synthetic raw evaluations,
were reused. No successful numerical result was repeated. Final outcome:
seven unique tests pass across eight test executions, one historical error
preserved. The audit has 82 passing records and one preserved initial failed
test record. Scientific settings, split, grammar and thresholds did not change.

## Provenance, accounting and limits

All {preserved['protected_evidence.json']} previous output files and
{preserved['prior_source_hashes.json']} earlier qgeom source files retain their
hashes. The {len(original)} original source/config/plan snapshot entries match;
the two repaired paths match their additional freeze. Stage-order verification
confirms design -> calibration -> coefficient freeze -> transfer pass -> withheld
responses. Every raw attempt and solve is accounted for. No prior budget entry
was changed and all STARTED records have terminal records.

Task numerical/test/control use is **{seconds:.12f}/60 seconds** in three
commands, including the initial failure and repair. Project cumulative use is
**{total:.12f}/900 seconds**; remaining **{900-total:.12f} seconds**. Maximum
command use {max(float(r['elapsed_seconds']) for r in commands):.12f}/30 seconds.
Production: 192 jets, 1152 scalar raw components; independent diagnostics: 54;
tomography: 27 solves; focused synthetic controls: 2 scalar raw evaluations.
CPU only, two numerical thread limits, one worker. Maximum recorded worker RSS
{summary['maximum_recorded_worker_RSS_bytes']} bytes; 2 GiB memory target is
advisory. Python 3.13.1, NumPy 2.2.2, SciPy 1.15.3. No installation, subagent,
paid API, GPU, Git commit or push occurred. AI usage is unavailable. Administrative
file/hash/package inspection is outside the scientific subprocess ledger.

The provisional S8 unit-integral normalization and unresolved pi^2 convention
issue remain. Finite-temperature quadrature remains unvalidated. Fixed-spectrum
local representation support does not establish general coefficient functions,
arbitrary Gamma/temperature/band-count validity, a periodic integrated formula,
or uniqueness modulo integration by parts. T004's eight original pointwise
redundancies and T003's integrated-signal limitation are unchanged. No total
derivative was inserted or removed to improve a local fit.

The ZIP includes both design/coefficient freezes, repair freeze and original
failure, local evidence, source/tests/diff, actual executed commands, versions,
Git state, exposure register, updated state and append-only ledger, and SHA256
manifest. No repeated historical archives are embedded. Packaging enforces the
10 MiB target and verifies CRC and every manifested payload hash.

## One proposed next step — not executed

Request online review of a separately bounded spectral coefficient-sampling
pilot using this fixed 11-coordinate representative and primary feature policy,
with prospectively frozen spectral/calibration/response-validation splits and
explicit derivative-quality gates. It would test how beta varies across energy
coordinates beyond these three anchors. No such samples, coefficient-function
fit or symbolic search has been performed or authorized here. Stop for review.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    doc=f'''# Ulrich fixed-spectrum response span — T005

**ULRICH_NLHE_T005 v1.0: RESPONSE_SPAN_SUPPORTED.** The fixed canonical 11-channel
library passes calibration, disjoint calibration-subset stability, x;yy tensor
transfer, and response-withheld y;xx/x;yy prediction at all three fixed spectra.
Worst response-withheld relative L2 error: {summary['primary_validation_max_relative_L2']:.12g}
(limit 1e-8). This is local representation evidence at T=0, mu=0, Gamma=.18,
not an exact formula or a learned spectral function.

The primary cached-feature Richardson combination was prescribed before labels.
Both unextrapolated diagnostic backends fail the calibration accuracy target;
those failures and the full coefficient sequences remain in the return.
All 192 geometries were already exposed; validation withheld responses only.
All 192 responses are now exposed. No post-validation refit occurred.

Seven unique tests passed after one workspace-fixture repair. The original
temporary-directory PermissionError and STOP remain preserved. Successful tests
were reused. Counts: 1152 production scalar components, 54 eigenbasis checks,
27 coefficient solves, two extra synthetic raw checks, zero new geometry grids.
Task use {seconds:.12f}/60 seconds; cumulative {total:.12f}/900.

T004 remains UNDERDETERMINED_BASIS with scoped audit acceptance; T003 remains
INCONCLUSIVE_INTEGRATED_SIGNAL. Normalization and finite-T limits persist.
See the [full return](../workflow/outbox/ULRICH_NLHE_T005_return.zip) for exact
coefficients, errors, source/diff, freezes, failures, commands and accounting.
Stop for online review. No spectral learning, next task or push is authorized.
'''
    (ROOT/'docs/ULRICH_NLHE_RESPONSE_SPAN.md').write_text(doc,encoding='utf-8')
    p=ROOT/'README.md';text=p.read_text(encoding='utf-8')
    assert '## Getting started' in text
    text=text.replace('## Getting started',
        'The [Ulrich fixed-spectrum response-span test](docs/ULRICH_NLHE_RESPONSE_SPAN.md)\n'
        'is **RESPONSE_SPAN_SUPPORTED** at its three prescribed spectra. Frozen\n'
        'coefficients predict response-withheld jets and the second Hall component;\n'
        'spectral-function learning remains unperformed.\n\n## Getting started',1)
    p.write_text(text,encoding='utf-8')
    p=ROOT/'AGENTS.md';text=p.read_text(encoding='utf-8')
    marker='(target <=10 MiB) with failures, exposures and cumulative accounting. Stop.\n'
    assert marker in text
    completion=f'''
T005 completed RESPONSE_SPAN_SUPPORTED on the fixed three spectra. Worst
response-withheld relative L2 {summary['primary_validation_max_relative_L2']:.12g}, below 1e-8;
primary calibration, subset and x;yy transfer gates passed. Both unextrapolated
diagnostic backends miss the calibration accuracy target; preserve their failures.
Seven unique tests passed after one temporary-directory fixture repair; original
failed test/STOP and immutable design/source snapshot remain. Counts: 192 jets,
1152 production scalar components, 54 eigenbasis checks, 27 solves, two synthetic
raw checks, no new geometry. All local jet responses are now exposed, not fresh
tests after tuning. Task {seconds:.12f}/60 seconds; cumulative {total:.12f}/900.
Read docs/ULRICH_NLHE_RESPONSE_SPAN.md and current_ulrich_response_span_task.
T003 and T004 local statuses remain unchanged. No spectral-function learning,
symbolic search, additional task, commit or push is authorized. Stop for review.
'''
    p.write_text(text.replace(marker,marker+completion,1),encoding='utf-8')

    for p in WORK.iterdir():
        if p.is_file():copy(p,OUT/p.name)
    shutil.copytree(WORK/'before',OUT/'before')
    shutil.copytree(WORK/'executed_source',OUT/'original_source')
    shutil.copytree(WORK/'repair_01',OUT/'repair_01')
    for path in effective:copy(ROOT/path,OUT/'source'/path)
    copy(ROOT/'scripts/package_ulrich_t005.py',OUT/'administration/package_ulrich_t005.py')
    copy(ROOT/'scripts/package_ulrich_t004.py',OUT/'administration/package_ulrich_t004.py')
    handoff=ROOT/'workflow/inbox/ULRICH_NLHE_T004_REVIEW_AND_T005_HANDOFF'
    shutil.copytree(handoff,OUT/'handoff')
    for name in read(handoff/'local_handoff/INPUT_HASHES.json')['T004_relative_inputs']:
        copy(ROOT/'workflow/outbox/ULRICH_NLHE_T004'/name,OUT/'T004_inputs'/name)
    copy(ROOT/'docs/ULRICH_NLHE_SOURCE_NORMALIZATION.md',OUT/'source_context/ULRICH_NLHE_SOURCE_NORMALIZATION.md')
    for c in commands:shutil.copytree(WORK/c['attempt_id'],OUT/'execution'/c['attempt_id'])
    save(OUT/'executed_commands.json',commands)
    exe=read(WORK/'versions.json')['executable'].replace('\\','/')
    text=['# Actually executed reproduction commands','',f'Working directory: `{ROOT}`.','',
        'These commands actually ran in order. The first records a failed test; the second',
        'uses the separately frozen repair source; the third uses frozen coefficients.',
        'The live task is now closed. A future replay needs separate authorization and',
        'an isolated preserved snapshot. Never reset the cumulative ledger.','', '```powershell']
    for c in commands:
        argv=read(WORK/c['attempt_id']/'command.json')['command'][2:]
        text.append(f"& '{exe}' -B scripts/run_framework_checks.py --task {TASK} --timeout 29 {c['attempt_id']} "+' '.join(argv))
    text+=['```','','original_source/ contains the first command source; source/ contains the repaired',
           'effective source used for calibration and validation. repair_01/ and REPAIR_01_FREEZE.json',
           'preserve the original failure and exact change. Both experimental freezes are unchanged.',
           'Each execution folder contains command/environment, stdout/stderr, timing and RSS.']
    (OUT/'EXECUTED_COMMANDS.md').write_text('\n'.join(text)+'\n',encoding='utf-8')
    save(OUT/'cache_and_source_provenance.json',dict(task_id=TASK,input_hashes=plan['input_hashes'],
        original_source_hashes=original,effective_source_hashes=effective,
        design_sha256=sha(WORK/'T005_DESIGN_FREEZE.json'),repair_sha256=sha(WORK/'REPAIR_01_FREEZE.json'),
        coefficient_freeze_sha256=sha(WORK/'T005_COEFFICIENT_FREEZE.json'),calibration_hashes=frozen['calibration_data_hashes']))
    save(OUT/'array_metadata.json',dict(files={p.relative_to(OUT).as_posix():npz_headers(p) for p in sorted(OUT.rglob('*.npz'))},
        canonical_order=names,anchor_order=exposure['spectral_anchors'],tensor_axes='a,b,c with x=0,y=1',
        features_shape='anchor,64 local probes,11 canonical channels,a,b,c',
        raw_stage_shape='anchor,32 stage-local probes,a,b,c',
        calibration_global_indices='64*anchor + 0..31',validation_global_indices='64*anchor + 32..63',
        subset_coefficients_shape='anchor,2 calibration subsets,11 coordinates',
        primary_backend=PRIMARY,physical_coefficients='beta=b*theta/d, no centering',
        no_new_global_periodic_data=True))
    edited=['AGENTS.md','README.md','scripts/run_framework_checks.py','workflow/state.json','workflow/budget_ledger.csv']
    added=['configs/ULRICH_NLHE_T005.json','src/qgeom/benchmarks/ulrich_nlhe/response_span_run.py',
           'tests/test_ulrich_response_span.py','scripts/package_ulrich_t005.py','docs/ULRICH_NLHE_RESPONSE_SPAN.md']
    diff=[]
    for path in edited+added:
        previous=(WORK/'before'/path).read_text(encoding='utf-8').splitlines(True) if path in edited else []
        current=(ROOT/path).read_text(encoding='utf-8').splitlines(True)
        diff.extend(difflib.unified_diff(previous,current,fromfile='a/'+path if previous else '/dev/null',tofile='b/'+path))
    (OUT/'changes.patch').write_text(''.join(diff),encoding='utf-8')
    save(OUT/'changed_files.json',dict(modified=edited,added=added,baseline='task-start snapshots; earlier uncommitted work preserved'))
    for path in ['AGENTS.md','README.md','workflow/state.json','workflow/budget_ledger.csv','docs/ULRICH_NLHE_RESPONSE_SPAN.md']:
        copy(ROOT/path,OUT/'live'/path)
    whitespace=subprocess.run(['git','diff','--check','--',*edited],cwd=ROOT,capture_output=True,text=True)
    save(OUT/'static_diff_check.json',dict(returncode=whitespace.returncode,stdout=whitespace.stdout,stderr=whitespace.stderr))
    assert whitespace.returncode==0,whitespace.stdout
    save(OUT/'git_after.json',dict(head=git('rev-parse','HEAD'),branch=git('branch','--show-current'),status=git('status','--short'),no_commit_or_push=True))
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT).as_posix())
    assert archive.stat().st_size<=10*1024**2
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(p)).hexdigest()==h for p,h in manifest.items())
        assert z.read('live/workflow/state.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('live/workflow/budget_ledger.csv')==ledger
        count=len(z.namelist())
    result=dict(task_id=TASK,status=status,archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        entries=count,CRC_passed=True,manifest_verified=True,state_and_ledger_match_live=True,
        return_under_10_MiB=True,previous_evidence_preserved=True,initial_test_failure_preserved=True,
        scientific_seconds=seconds,project_cumulative_seconds=total,next_task_started=False)
    save(archive.with_suffix('.validation.json'),result)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
