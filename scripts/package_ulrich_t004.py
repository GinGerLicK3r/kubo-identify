"""Package completed T004 evidence using standard-library I/O only; no science rerun."""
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

ROOT = Path(__file__).resolve().parents[1]
TASK = 'ULRICH_NLHE_T004'
WORK = ROOT / 'workflow/work' / TASK
OUT = ROOT / 'workflow/outbox' / TASK


def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def save(p, value):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def copy(a, b):
    b = Path(b)
    b.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(a, b)


def rows(p):
    with Path(p).open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT, text=True, encoding='utf-8')


def table(headers, data):
    return '\n'.join(['| ' + ' | '.join(headers) + ' |',
                      '|' + '|'.join(['---'] * len(headers)) + '|'] +
                     ['| ' + ' | '.join(map(str, row)) + ' |' for row in data])


def npz_headers(path):
    """Read saved array headers, without importing NumPy or evaluating arrays."""
    result = {}
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            with z.open(name) as f:
                assert f.read(6) == b'\x93NUMPY'
                version = tuple(f.read(2))
                width = 2 if version == (1, 0) else 4
                length = struct.unpack('<H' if width == 2 else '<I', f.read(width))[0]
                header = ast.literal_eval(f.read(length).decode('utf-8' if version == (3, 0) else 'latin1'))
                result[name[:-4]] = header
    return result


def main():
    assert not OUT.exists(), 'Never overwrite a completed return'
    archive = OUT.parent / (TASK + '_return.zip')
    assert not archive.exists()
    metrics = read(WORK / 'metrics.json')
    status = metrics['status']
    assert status == 'UNDERDETERMINED_BASIS'
    assert len(metrics['checks']) == 311 and all(c['passed'] for c in metrics['checks'])
    assert metrics['tests'] == dict(run=5, errors=0, failures=0)
    assert metrics['new_Kubo_evaluations'] == metrics['coefficient_fits'] == 0
    assert len(metrics['grids_completed']) == 4 and not metrics['new_final_holdouts']
    preservation = {}
    for name in ('protected_evidence.json', 'prior_source_hashes.json', 'source_manifest.json'):
        hashes = read(WORK / name)
        for path, digest in hashes.items():
            assert sha(ROOT / path) == digest, path
        preservation[name] = len(hashes)
    source = read(WORK / 'source_manifest.json')
    batch = read(WORK / 'EXECUTION_BATCH_FREEZE.json')
    assert sha(ROOT / 'scripts/run_ulrich_t004_batch.py') == batch['driver_sha256']
    assert sha(WORK / 'T004_GRAMMAR_FREEZE.json') == batch['original_grammar_freeze_sha256']
    plan = read(WORK / 'PLAN.json')
    for path, digest in plan['input_hashes'].items():
        assert sha(ROOT / path) == digest, path
    old = (WORK / 'before/workflow/budget_ledger.csv').read_bytes()
    ledger = (ROOT / 'workflow/budget_ledger.csv').read_bytes()
    assert ledger.startswith(old)
    accounting = rows(ROOT / 'workflow/budget_ledger.csv')
    assert {r['command_id'] for r in accounting if r['status'] == 'STARTED'} == {
        r['command_id'] for r in accounting if r['status'] != 'STARTED'}
    commands = [r for r in accounting if r['task_id'] == TASK and r['status'] != 'STARTED']
    assert len(commands) == 4 and all(r['status'] == 'PASSED' for r in commands)
    for command in commands:
        guard = read(WORK / command['attempt_id'] / 'raw_call_guard.json')
        assert guard['guard_installed'] and guard['new_Kubo_evaluations'] == 0 and not guard['attempts']
    seconds = sum(float(r['elapsed_seconds']) for r in commands)
    state = read(ROOT / 'workflow/state.json')
    before = read(WORK / 'before/workflow/state.json')
    assert state['current_ulrich_bz_task'] == before['current_ulrich_bz_task']
    assert all(state['per_task_consumption'][k] == v for k, v in before['per_task_consumption'].items())
    assert state['per_task_consumption'][TASK]['status'] == 'IMPLEMENTING'
    total = state['cumulative_numerical_subprocess_seconds']
    assert seconds == state['per_task_consumption'][TASK]['numerical_subprocess_seconds']
    assert abs(total - read(WORK / 'PREFLIGHT.json')['cumulative_seconds'] - seconds) < 1e-9
    assert seconds <= 70 and total <= 900 and max(float(c['elapsed_seconds']) for c in commands) <= 25
    assert git('rev-parse', 'HEAD') == read(WORK / 'git_before.json')['head']

    grids = rows(WORK / 'grid_structural_rank.csv')
    jets = rows(WORK / 'local_jet_rank.csv')
    derivatives = rows(WORK / 'derivative_step_convergence.csv')
    ibp_rows = rows(WORK / 'IBP_divergence_checks.csv')
    raw = rows(WORK / 'raw_Hall_reuse_checks.csv')
    null = read(WORK / 'structural_nullspace.json')
    ibp = read(WORK / 'IBP_equivalence_classes.json')
    identities = read(WORK / 'pointwise_identity_checks.json')
    names = next(iter(null['records'].values()))['names']
    relations = [(r['dependent'], r['base'], r['factor']) for r in identities[:8]]
    dependent = {d: (b, f) for d, b, f in relations}
    canonical = [n for n in names if n not in dependent]
    mapping = {n: {dependent[n][0]: dependent[n][1]} if n in dependent else {n: 1} for n in names}
    assert len(canonical) == 11
    assert len(raw) == 8 and len(ibp_rows) == 192
    assert all(int(r['rank']) == 11 for r in grids + jets)
    checks = metrics['checks']

    def checkmax(prefix, field='normalized_error'):
        return max(c[field] for c in checks if c['check'].startswith(prefix))

    summary = dict(task_id=TASK, version='1.0', status=status, necessary_condition_audit_complete=True,
        tests_passed=5, pipeline_checks_passed=311, pipeline_checks_failed=0,
        original_columns=19, stable_rank=11, algebraic_redundancies=8,
        geometry_grids=4, cached_raw_arrays_reused=8, local_jets=192,
        local_jet_rank_designs=18, grid_rank_designs=6, full_basis_half_bank_checks=12,
        geometry_minimum_gap=min(json.loads(c['details'])['minimum_gap'] for c in checks if c['check']=='finite_and_gap'),
        maximum_gauge_residual=checkmax('gauge_phase'), maximum_orbital_residual=checkmax('constant_orbital'),
        maximum_interband_metric_residual=checkmax('direct_interband_metric'),
        maximum_det_identity_residual=checkmax('det_metric_curvature_identity'),
        maximum_algebraic_identity_absolute_error=max(r['absolute_error'] for r in identities),
        maximum_algebraic_identity_normalized_error=max(r['normalized_error'] for r in identities),
        maximum_null_projector_distance=max(r['null_projector_distance'] for r in null['span_comparisons']),
        maximum_IBP_mean_absolute=max(abs(float(r['mean'])) for r in ibp_rows),
        maximum_IBP_pointwise_absolute=max(float(r['maxabs']) for r in ibp_rows),
        IBP_component_checks=192, IBP_refinement_pairs=12,
        original_channels_uniquely_identifiable=False, reduced_span_structurally_plausible=True,
        response_in_candidate_span_established=False, new_Kubo_evaluations=0, coefficient_fits=0,
        new_final_holdouts=[], scientific_test_seconds=seconds, task_limit_seconds=70,
        scientific_commands=4, repair_cycles_used=0, execution_batching_adjustments=1,
        project_cumulative_seconds=total, project_ceiling_seconds=900, project_remaining_seconds=900-total,
        T003_status_preserved='INCONCLUSIVE_INTEGRATED_SIGNAL', next_task_authorized=False,
        github_push_performed=False)
    exposure = dict(task_id=TASK, models={'U1':'previously_exposed_calibration','U2':'previously_exposed_calibration'},
        grids=[64,96], chemical_potentials={'U1':[-2.9,-3.35],'U2':[-3.05,-3.5]},
        new_global_Hamiltonians=[], new_final_holdouts=[], reused_raw_arrays=8, new_raw_labels=0,
        local_jets=dict(role='exposed geometry-only structural probes, not reserved response tests',
                        seed=20261019, count=192, anchors=[[-2,1.5],[-.4,2.5],[-3,.2]],
                        raw_labels_computed=False), next_task_authorized=False)

    # All scientific and integrity assertions precede administrative finalization.
    OUT.mkdir()
    changes = {}
    for key, value in [('active_task_id',TASK), ('latest_return_path',f'workflow/outbox/{TASK}/report.md'),
                       ('scientific_status',status)]:
        if state.get(key) != value:
            changes[key] = dict(before=state.get(key), after=value)
        state[key] = value
    pointer = dict(utc=datetime.now(timezone.utc).isoformat(),
                   reason='Complete bounded T004 necessary-condition audit; preserve T003 and stop for review.', changes=changes)
    state['workflow_pointer_history'].append(pointer)
    state['state_version'] += 1
    state['per_task_consumption'][TASK].update(status=status, remaining_seconds=70-seconds,
        tests_passed=5, checks_passed=311, new_Kubo_evaluations=0, coefficient_fits=0,
        stopped_for_review=True, return_path=f'workflow/outbox/{TASK}/report.md')
    state['current_ulrich_identifiability_task'].update(status=status, completed_utc=pointer['utc'],
        scientific_seconds=seconds, scientific_commands=4, repair_cycles_used=0,
        return_path=f'workflow/outbox/{TASK}/report.md', packet_path=f'workflow/outbox/{TASK}_return.zip',
        freeze_path=f'workflow/work/{TASK}/T004_GRAMMAR_FREEZE.json',
        freeze_sha256=sha(WORK/'T004_GRAMMAR_FREEZE.json'), summary=summary)
    state['ulrich_identifiability_exposure_register'] = exposure
    save(ROOT / 'workflow/state.json', state)
    save(OUT / 'summary_metrics.json', summary)
    save(OUT / 'exposure_register.json', exposure)
    save(OUT / 'pointer_reconciliation_final.json', pointer)
    save(OUT / 'preservation_audit.json', dict(preserved_counts=preservation,
        previous_per_task_records_unchanged=True, T003_current_state_unchanged=True,
        previous_outputs_and_qgeom_sources_match=True, frozen_sources_match=True,
        batch_driver_matches_prospective_freeze=True, all_STARTED_events_reconciled=True,
        old_ledger_prefix_unchanged=True, old_ledger_prefix_bytes=len(old),
        old_ledger_prefix_sha256=hashlib.sha256(old).hexdigest()))
    save(OUT / 'canonical_basis_mapping.json', dict(task_id=TASK,
        classification='POINTWISE_ALGEBRAIC_CANONICALIZATION', original_order=names,
        canonical_order=canonical, original_column_in_canonical_coordinates=mapping,
        relations=relations, response_coefficients_fitted=False,
        interpretation='Algebraic representative after Hall projection; QR pivot bases are separately recorded.'))

    grid_table = table(['Design','N','Rank / columns','Retained scaled condition'],
        [[r['model'],r['N'],r['rank']+'/19',f"{float(r['condition']):.9g}"] for r in grids])
    jet_table = table(['Anchor','FD step','Full rank / condition','First-half rank / condition','Second-half rank / condition'],
        [[f"({group[0]['xi_minus']}, {group[0]['xi_plus']})",group[0]['step']] +
         [f"{r['rank']} / {float(r['condition']):.9g}" for r in group]
         for group in [jets[i:i+3] for i in range(0,len(jets),3)]])
    derivative_table = table(['Model / primitive','Error at 2pi/64','Error at 2pi/96','Error at pi/96','Refinement ratios'],
        [[group[0]['model']+' / '+group[0]['primitive']] +
         [f"{float(r['RMS_error']):.9g}" for r in group] +
         [', '.join(f"{float(r['previous_error_ratio']):.6g}" for r in group[1:])]
         for group in [derivatives[i:i+3] for i in range(0,len(derivatives),3)]])
    raw_table = table(['Case','N','L2 norm','RMS','BZ mean','Cancellation index'],
        [[r['model']+', mu='+r['mu'],r['N']] +
         [f"{float(r[k]):.10g}" for k in ['L2_norm','RMS','BZ_mean','cancellation_index']] for r in raw])
    ibp_table = table(['Model / F / family','Product error N64','Product error N96','Ratio'],
        [[r['model']+' / '+r['prefactor']+' / '+str(r['family'])] +
         [f"{r[k]:.9g}" for k in ['error_N64','error_N96','ratio']] for r in ibp['product_rule_refinement']])
    boundary = '''# Boundary assumptions and equivalence classes

**A. Pointwise algebra.** The eight relations in canonical_basis_mapping.json
hold after the accepted Hall projector, before integration. For a symmetric
rank-two tensor S, T_abc=w_a S_bc and U_abc=(w_b S_ac+w_c S_ab)/2 obey
T+2U fully symmetric, hence P_H U=-P_H T/2. The same index argument applies
to derivatives of the symmetric metric. This proves the G2/G5/D2 relations.
In two dimensions the antisymmetry of Omega leaves one independent component;
direct evaluation of the y;xx and x;yy Hall components gives O2=(2/3)O1,
and O4[n]=(2/3)O3[n]. Input-index symmetry and vanishing fully symmetric part
fix the other components. These are tensor-index identities; numerical SVD
alone would not prove them. Full tensor residuals and independent synthetic
primitive tests are retained. Factors do not imply the original raw tensors
were proportional before Hall projection.

**B. Integrated equivalence.** Use the smooth, periodic, noncrossing full BZ
with endpoint-excluded centered periodic differences, and F=Delta or d0.
The six fields are V_l=delta_la F g_bc (family 0),
(delta_lb F g_ac+delta_lc F g_ab)/2 (family 1), and
(delta_lb F Omega_ac+delta_lc F Omega_ab)/2 (family 2).
For F=Delta their expanded, Hall-projected divergences are respectively
Delta G1+G4[+]-G4[-], Delta G2+G5[+]-G5[-],
and Delta O1+O3[+]-O3[-]. For F=d0 replace Delta by d0 and each
band difference by half the band sum. In the continuum their BZ integrals
vanish. At finite mesh the direct divergence has zero arithmetic mean to
roundoff, while the separately expanded product rule has measured truncation.
Family 1 is -1/2 family 0 after Hall projection, also a category-A relation.
These concrete representatives are fixed in advance; no pointwise column
was discarded using its small integral. Local polynomial jets are not periodic
models and supply no BZ identity.

Only constant multiples of these integrated identities are asserted. An
unknown energy-dependent C cannot be moved outside a divergence: differentiating
C introduces additional terms. T=0 occupation steps are not smooth prefactors;
Fermi-surface/distribution contributions are outside this calculation.

**C. Numerical dependence.** RMS-scaled signed differences, SVD and QR are
numerical diagnostics, with no centering and threshold 1e-10. Generic outputs
label near proportional pairs NUMERICALLY_NEAR_DEPENDENT; only pairs separately
proved in category A are upgraded to identities. Small singular values or
small BZ means alone are not identities, unique physical term selections, or
evidence that the Kubo response lies in this span.
'''
    (OUT/'BOUNDARY_AND_EQUIVALENCE_NOTES.md').write_text(boundary,encoding='utf-8')
    report = f'''# ULRICH_NLHE_T004 v1.0 — Pointwise identifiability and BZ equivalence audit

**Outcome: UNDERDETERMINED_BASIS.** The prescribed 19 Hall-projected channels
have rank **11**, consistently across all four periodic geometries, two
equal-model combinations, three fixed-spectrum anchors, both half-banks and
both local finite-difference steps. Eight tensor-algebra identities account
for the redundancy. The original 19 coefficient channels cannot be uniquely
separated. The reduced span is structurally plausible on these probes; whether
it represents the Kubo response is **untested**. No coefficient was fitted.

Five focused tests and all 311 pipeline checks passed. This is completion of
the bounded necessary-condition audit, not formula recovery or authorization
for another task. T003 remains **INCONCLUSIVE_INTEGRATED_SIGNAL**.

## Frozen scope and implementation

The handoff and live state were read first. No earlier T004 attempt existed.
All 367 T003 manifest entries and the eight N64/unshifted-N96 raw caches were
verified before reuse. U1 at mu=-2.90/-3.35 and U2 at mu=-3.05/-3.50 retain
T=0, Gamma=.18, q=0 and e=hbar=kB=1. The raw Kubo evaluator, accepted tensor
projector and prior models were unchanged. A runtime guard recorded zero raw
response calls in every scientific subprocess. Geometry was computed once
per model/grid and reused across chemical potentials.

The exact 19-template grammar, source/config hashes, four shared k anchors,
derivative checks, rank policy, all 192 jets and six IBP fields were frozen
before candidate arrays or ranks. T004_GRAMMAR_FREEZE.json file SHA256:
`{sha(WORK/'T004_GRAMMAR_FREEZE.json')}`.
Full formulas/order are in the freeze and source grammar. All candidates are
constructed as full tensors, symmetrized in their input indices, Hall projected,
and only then reduced to y;xx. The metric and curvature use the lower band;
both bands supply independent velocities and Hellmann–Feynman Hessians.

New generic modules provide band-jet geometry, structural SVD/QR diagnostics
and periodic differences/divergences. The benchmark adapter owns the grammar,
fixed inputs and audit. Numerical projector derivatives use existing spectral
projector code; geometric derivatives finite-difference gauge-invariant scalar
arrays, never eigenvectors. The Hessian includes the virtual interband term
2 Re(V_nm^i V_mn^j)/(E_n-E_m). No source-derived spectral factor, occupation,
published final coefficient or response-driven feature selection entered the
library. Focused tests cover the HF term, g/Omega normalization, rank/null maps,
independent synthetic tensor identities, periodic derivatives and import boundaries.

## Geometry and derivative quality

All arrays were finite. Minimum sampled gap was {summary['geometry_minimum_gap']:.12g},
above 1. Maximum normalized phase-gauge residual was {summary['maximum_gauge_residual']:.9g};
constant-orbital covariance {summary['maximum_orbital_residual']:.9g}; independent
interband metric {summary['maximum_interband_metric_residual']:.9g}; and
det(g)-Omega_xy^2/4 {summary['maximum_det_identity_residual']:.9g}.
All meet 1e-10. The determinant scale is per-point trace(g)^2, floor 1e-24;
absolute errors are retained in geometry_backend_checks.csv, including near
zeros. Both-band metric equality and curvature opposition passed.

Four common anchors were (0.17,-0.29), (0.83,0.42), (-1.07,1.21), (2.13,-0.71).
Higher-resolution FD references use steps 1e-4 and 5e-5 for g/Omega;
velocity derivatives are checked against the independent HF Hessian.
The prospective reference-agreement gate was RMS <=1e-9 OR relative RMS <=1e-6;
refinement requires nonincreasing RMS error with 1e-10 roundoff allowance.
Actual tensor values, references and errors are saved, not only pass flags.

{derivative_table}

Local-jet step .001 to .0005 changes have relative L2 values
1.05794664278e-6 (dmetric), 7.44757889737e-7 (dcurvature), and
1.61106862077e-7 (candidate columns); ranks remain unchanged. Finite differences
are not claimed exact and these probes are not a global convergence theorem.

## Periodic-grid and fixed-spectrum ranks

RMS scaling uses each design without centering; singular-value threshold is
sigma_j/sigma_1 >1e-10. Raw singular spectra, scaled spectra, RMS values,
zero/duplicate lists, null vectors, QR pivots and original-to-basis maps are
saved in the rank CSVs and structural_nullspace.json. No zero columns occur.
Equal-model combinations give the two models equal weight; repeated mu does
not create an extra geometric realization.

{grid_table}

Local jets use H0=diag(xi_minus,xi_plus); Pauli coefficients I,x,y,z for Jx/Jy
are iid normal scaled .5, and Hxx/Hxy/Hyy scaled .35, with Hxy=Hyx. Seed
20261019, PCG64, 64 jets at each of three anchors, zero rejections. All exact
coefficients and draw order were frozen. Each bank is split into the first
and last 32 probes without tuning. Local spectral gaps were checked at the
derivative sample points. No Kubo label was generated for any local jet.

{jet_table}

All 12 full-bank QR bases retain rank 11 on the corresponding halves, with
retained scaled conditions 4.21900459–8.57477099, below the warning threshold
100. Maximum dependency-null-projector distance versus U1 N96 is
{summary['maximum_null_projector_distance']:.9g}. QR names can differ among
exactly equivalent columns; their dependency spans agree. QR is a coordinate
choice, not physical term selection. Periodic-grid rank alone would not prove
fixed-energy identifiability; the separate fixed-spectrum probes address that
necessary condition within this limited grammar.

## Algebraic reduced representative

All relations here refer to Hall-projected tensors:

- G2 = -G1/2.
- G5[-] = -G4[-]/2 and G5[+] = -G4[+]/2.
- O2 = (2/3) O1.
- O4[-] = (2/3) O3[-] and O4[+] = (2/3) O3[+].
- D2[-] = -D1[-]/2 and D2[+] = -D1[+]/2.

One canonical 11-channel representative is
`{', '.join(canonical)}`.
canonical_basis_mapping.json gives the exact map from all 19 originals.
Only combinations such as c_G1-c_G2/2 or c_O1+(2/3)c_O2 could be identified,
not the individual original coefficients. The relations follow from index
algebra independently of the SVD, as explained in BOUNDARY_AND_EQUIVALENCE_NOTES.md.
All 32 full-tensor grid identity checks passed; maximum absolute residual
{summary['maximum_algebraic_identity_absolute_error']:.9g}, maximum normalized
residual {summary['maximum_algebraic_identity_normalized_error']:.9g}.
The eight relations impose rank at most 11 generally; observed rank 11 is
evidence of no additional dependency on these probes, not universal sufficiency.

## Integrated IBP equivalence and response diagnostics

Six fields use F=Delta or d0 times delta_la g_bc, sym(delta_lb g_ac), or
sym(delta_lb Omega_ac). Their full Hall-projected direct divergences and
independently expanded product forms are saved. All 192 component-mean checks
meet max(1e-12,1e-10*RMS); largest absolute BZ mean is
{summary['maximum_IBP_mean_absolute']:.9g}, while the largest pointwise divergence
is {summary['maximum_IBP_pointwise_absolute']:.9g}. Components vanishing by Hall
symmetry have roundoff-sized RMS, so their mean/RMS ratios can be about .0173;
they pass the explicit absolute floor, not an artificially favorable relative
claim. Nontrivial components have maximum mean/RMS 7.68331112e-17.

{ibp_table}

Every product-rule discrepancy improves with refinement. The error ratios
2.23327–2.24077 are consistent with the centered-difference truncation expected
from a 96/64 refinement, without asserting exact finite-mesh Leibniz rules.
Category A pointwise identities, category B periodic integrated equivalences,
and category C unproved numerical near-collinearity remain separate. No
pointwise column was removed using an integrated identity. Unknown spectral
coefficient multiples require derivatives of those coefficients; discontinuous
T=0 occupation factors require separate distribution/boundary terms.

The eight cached responses satisfy hall=(2/3)*(yxx-xxy) with zero recorded
projection error. All are finite, nonzero and sign-changing:

{raw_table}

These label checks are diagnostic only. Small signed means do not reject a
locally nonzero response or prove it is a total derivative. No regression,
coefficient tomography, neural training, symbolic search or source-answer
comparison was performed. Library response coverage remains untested.

## Limits, preservation and accounting

The grammar is a predetermined necessary-condition hypothesis, not a complete
classification of all possible nonlinear Hall structures (no added Levi-Civita
families). The provisional S8 unit-integral spectral normalization still has
the unresolved main-text/S1 pi^2 discrepancy. T001's finite-T quadrature failure
remains in the record; no finite-T repair occurred. T003's original integrated
signal decision and every previous per-task record are unchanged.

All {preservation['protected_evidence.json']} prior output files and
{preservation['prior_source_hashes.json']} prior qgeom files are hash-preserved;
all {len(source)} original frozen execution paths and the subsequently frozen
batch driver match their hashes. All old ledger bytes remain an unchanged
prefix and every STARTED event has a terminal record. There were zero failed
scientific commands, numerical repairs or scientific-setting changes. After
the first two successful commands, remaining stages were prospectively grouped
to reduce repeated startup cost; EXECUTION_BATCH_FREEZE.json preserves that
one execution adjustment. No successful computation was repeated.

Task use: **{seconds:.12f}/70 seconds** across four commands, maximum
{max(float(c['elapsed_seconds']) for c in commands):.12f}/25 seconds per command.
Project cumulative use: **{total:.12f}/900 seconds**, remaining
**{900-total:.12f} seconds**. CPU only, two threads, one worker. Python 3.13.1,
NumPy 2.2.2, SciPy 1.15.3 were already available. No installation, subagent,
GPU, paid API, commit or push occurred. Standard-library packaging and static
inspection do not run numerical science and are outside that subprocess ledger.
The unused task allowance is not permission for another calculation.

The packet includes full candidate/primitive/IBP arrays, all diagnostics, exact
executed source, task-only diff, original handoff, tests/logs, actual reproduction
commands, seeds/config/hashes, Git state, exposure registry and final state/ledger.
The live accounted runner closes T004 after this decision. No automatic replay
or budget reset is authorized. SHA256 and ZIP CRC are verified after assembly.

## One proposed next task — not executed

Seek separate review and authorization for a bounded **11-span fixed-spectrum
tomography feasibility test**: freeze this reduced representative and an
independent train/validation response-probe split before generating any new
raw labels, then test response-span residuals and coefficient stability. Its
purpose would be to test the presently unknown response coverage; no function
learning, source-answer identity or extension of T004 is implied. No next task
is started or authorized by this return.
'''
    (OUT/'report.md').write_text(report,encoding='utf-8')
    doc = f'''# Ulrich geometric identifiability — T004

**ULRICH_NLHE_T004 v1.0: UNDERDETERMINED_BASIS.** The prescribed 19-channel
Hall-projected library has rank 11 on all four periodic grids and every fixed
spectral anchor, half-bank and FD step. Eight tensor-algebra relations explain
the redundancy. An explicit canonical 11-channel map is retained in the return.

Five focused tests and 311 numerical checks passed. Gauge, orbital covariance,
independent interband metric, two-band identities and derivative refinement
checks passed. The six periodic IBP fields have zero discrete BZ means to
roundoff, despite locally nonzero divergences. Their product expansions show
the expected finite-difference refinement. Unknown spectral coefficients
cannot be freely quotiented by these integrated identities.

All eight T003 raw arrays were reused; zero Kubo evaluations or coefficient fits
were performed. The reduced span is structurally plausible on these probes,
but whether the Kubo response belongs to it remains untested. T003 stays
INCONCLUSIVE_INTEGRATED_SIGNAL; prior normalization and finite-T limits remain.

Task use {seconds:.12f}/70 seconds; cumulative {total:.12f}/900.
No numerical repair or scientific setting change; one prospective execution
batching adjustment reduced startup overhead. Full report, arrays, code/diff,
tests/logs, freezes and accounting are in the
[return packet](../workflow/outbox/ULRICH_NLHE_T004_return.zip).
Stop for review. No next task or GitHub push is authorized.
'''
    (ROOT/'docs/ULRICH_NLHE_IDENTIFIABILITY.md').write_text(doc,encoding='utf-8')
    readme = ROOT/'README.md'
    text = readme.read_text(encoding='utf-8')
    assert '## Getting started' in text
    text = text.replace('## Getting started',
        'The [Ulrich identifiability audit](docs/ULRICH_NLHE_IDENTIFIABILITY.md) is\n'
        '**UNDERDETERMINED_BASIS**: eight tensor identities reduce 19 channels to\n'
        'a stable 11-dimensional span. Geometry and IBP checks passed; Kubo response\n'
        'coverage remains untested and no coefficients were fitted.\n\n## Getting started',1)
    readme.write_text(text,encoding='utf-8')
    agents = ROOT/'AGENTS.md'
    text = agents.read_text(encoding='utf-8')
    marker = 'essential geometry failure, preserve all data, and return ULRICH_NLHE_T004_return.zip.\n'
    assert marker in text
    completion = f'''
T004 completed UNDERDETERMINED_BASIS: all fixed designs have rank 11/19, with
eight pointwise tensor-algebra relations and a canonical map retained. Five
tests and 311 checks passed, including geometry and six periodic IBP fields.
The reduced span is structurally plausible; Kubo response coverage is untested.
Eight T003 caches reused, zero new Kubo labels or coefficient fits. T003's
INCONCLUSIVE_INTEGRATED_SIGNAL remains unchanged. No numerical repair; one
prospective execution batching adjustment, no settings change. Task use
{seconds:.12f}/70 seconds; cumulative {total:.12f}/900. Read
docs/ULRICH_NLHE_IDENTIFIABILITY.md, current_ulrich_identifiability_task and the
return packet. Preserve all earlier evidence. No next task or push authorized.
'''
    agents.write_text(text.replace(marker,marker+completion,1),encoding='utf-8')

    for p in WORK.iterdir():
        if p.is_file():
            copy(p,OUT/p.name)
    shutil.copytree(WORK/'before',OUT/'before')
    shutil.copytree(WORK/'executed_source',OUT/'source')
    shutil.copytree(WORK/'grids',OUT/'grids')
    copy(ROOT/'scripts/run_ulrich_t004_batch.py',OUT/'source/scripts/run_ulrich_t004_batch.py')
    copy(ROOT/'scripts/package_ulrich_t004.py',OUT/'administration/package_ulrich_t004.py')
    shutil.copytree(ROOT/'workflow/inbox/ULRICH_NLHE_T004_IDENTIFIABILITY_HANDOFF',OUT/'handoff')
    for path in plan['input_hashes']:
        copy(ROOT/path,OUT/'upstream'/path)
    for command in commands:
        shutil.copytree(WORK/command['attempt_id'],OUT/'execution'/command['attempt_id'])
    save(OUT/'executed_commands.json',commands)
    exe = read(WORK/'versions.json')['executable'].replace('\\','/')
    command_text = ['# Actually executed reproduction commands','',f'Working directory: `{ROOT}`.','',
        'These four commands actually ran, in order, with the frozen sources and inputs.',
        'The live task is now closed. A future replay needs separate authorization and an',
        'isolated preserved snapshot. Never reset the live cumulative ledger.','', '```powershell']
    for c in commands:
        argv = read(WORK/c['attempt_id']/'command.json')['command'][2:]
        command_text.append(f"& '{exe}' -B scripts/run_framework_checks.py --task {TASK} --timeout 24 {c['attempt_id']} " + ' '.join(argv))
    command_text += ['```','',
        'The grids batch executes U1 N96, U2 N64, U2 N96; diagnostics executes derivatives,',
        'jets, ranks, IBP and finish. EXECUTION_BATCH_FREEZE.json records this prospective',
        'grouping; the original grammar and scientific sources were unchanged.',
        'Each execution directory contains argv/environment, stdout/stderr, timing, process',
        'status and the runtime zero-Kubo-call guard. No failed science output was discarded.']
    (OUT/'EXECUTED_COMMANDS.md').write_text('\n'.join(command_text)+'\n',encoding='utf-8')
    save(OUT/'cache_and_source_provenance.json',dict(task_id=TASK,
        original_frozen_source_hashes=source, additional_batch_driver_hash=batch['driver_sha256'],
        input_hashes=plan['input_hashes'], grammar_freeze_file_sha256=sha(WORK/'T004_GRAMMAR_FREEZE.json'),
        local_jet_manifest_sha256=sha(WORK/'local_jet_manifest.json'),
        reused_Kubo_cache_count=8, new_Kubo_evaluations=0, source_answer_comparison=False))
    save(OUT/'grammar_manifest.json',dict(task_id=TASK,names=names,
        full_formulas='T004_GRAMMAR_FREEZE.json and source/src/qgeom/benchmarks/ulrich_nlhe/identifiability_grammar.py',
        representative_geometry='lower band; both bands independently for velocities and Hessians',
        order='full tensors -> input-index symmetrization -> accepted Hall projection -> y;xx',
        frozen_before_candidates_and_rank=True, algebraic_canonical_order=canonical))
    metadata = {p.relative_to(OUT).as_posix():npz_headers(p) for p in sorted(OUT.rglob('*.npz'))}
    save(OUT/'array_metadata.json',dict(task_id=TASK, files=metadata, candidate_order=names,
        tensor_axes='Trailing a,b,c (x=0,y=1); candidate axis immediately precedes a,b,c',
        grid_axes='ij, kx first, ky second; -pi+2*pi*j/N, endpoint excluded',
        band_axes='minus then plus; metric/curvature [...,band,i,j], velocities [...,band,i], Hessian [...,band,i,j]',
        geometric_derivative_axes='lower-band only [...,l,i,j]',
        local_jet_order='anchors 0,1,2, each 64 consecutive probes; first/second halves each 32',
        raw_label_integration='float64 arithmetic mean = BZ integral d^2k/(2pi)^2',
        finite_difference_references='Higher-resolution diagnostics, not exact derivatives'))
    for path in ['AGENTS.md','README.md','workflow/state.json','workflow/budget_ledger.csv','docs/ULRICH_NLHE_IDENTIFIABILITY.md']:
        copy(ROOT/path,OUT/'live'/path)
    edited = ['AGENTS.md','README.md','scripts/run_framework_checks.py','workflow/state.json','workflow/budget_ledger.csv']
    added = ['configs/ULRICH_NLHE_T004.json','src/qgeom/geometry/band_jets.py',
        'src/qgeom/validation/structural_identifiability.py','src/qgeom/validation/ibp_equivalence.py',
        'src/qgeom/benchmarks/ulrich_nlhe/identifiability_grammar.py',
        'src/qgeom/benchmarks/ulrich_nlhe/identifiability_run.py','tests/test_structural_identifiability.py',
        'scripts/run_ulrich_t004.py','scripts/run_ulrich_t004_batch.py','scripts/package_ulrich_t004.py',
        'docs/ULRICH_NLHE_IDENTIFIABILITY.md']
    diff = []
    for path in edited + added:
        previous = (WORK/'before'/path).read_text(encoding='utf-8').splitlines(True) if path in edited else []
        current = (ROOT/path).read_text(encoding='utf-8').splitlines(True)
        diff.extend(difflib.unified_diff(previous,current,fromfile='a/'+path if previous else '/dev/null',tofile='b/'+path))
    (OUT/'changes.patch').write_text(''.join(diff),encoding='utf-8')
    save(OUT/'changed_files.json',dict(modified=edited,added=added,baseline='task-start snapshots, preserving earlier uncommitted work'))
    whitespace = subprocess.run(['git','diff','--check','--',*edited],cwd=ROOT,capture_output=True,text=True)
    save(OUT/'static_diff_check.json',dict(command=['git','diff','--check','--',*edited],
        returncode=whitespace.returncode,stdout=whitespace.stdout,stderr=whitespace.stderr))
    assert whitespace.returncode == 0, whitespace.stdout
    save(OUT/'git_after.json',dict(head=git('rev-parse','HEAD'),branch=git('branch','--show-current'),
        status=git('status','--short'),no_commit_or_push=True))
    assert git('rev-parse','HEAD') == read(WORK/'git_before.json')['head']
    manifest = {p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob('*')) if p.is_file()}
    save(OUT/'MANIFEST_SHA256.json',manifest)
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file():
                z.write(p,p.relative_to(OUT).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(p)).hexdigest()==h for p,h in manifest.items())
        assert z.read('live/workflow/state.json')==(ROOT/'workflow/state.json').read_bytes()
        assert z.read('live/workflow/budget_ledger.csv')==ledger
        entries = len(z.namelist())
    result = dict(task_id=TASK,status=status,archive=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,
        entries=entries,CRC_passed=True,manifest_verified=True,state_and_ledger_match_live=True,
        previous_outputs_preserved=True,scientific_seconds=seconds,project_cumulative_seconds=total,
        response_span_tested=False,next_task_started=False)
    save(archive.with_suffix('.validation.json'),result)
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
