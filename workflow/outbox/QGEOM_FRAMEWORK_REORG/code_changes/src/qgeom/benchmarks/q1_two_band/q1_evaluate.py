"""One bounded, checkpointed Q1_2B_T001 batch with separate error budgets."""
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import traceback

import numpy as np
from qgeom.core.domain import periodic_grid
import qgeom.benchmarks.q1_two_band.q1_kernel as kernel; import qgeom.benchmarks.q1_two_band.q1_geometry as geometry; import qgeom.benchmarks.q1_two_band.q1_diagnostic as diagnostic

ROOT = Path(__file__).resolve().parents[4]
WORK = ROOT/'workflow/work/Q1_2B_T001'
CONFIG = ROOT/'configs/Q1_2B_T001.json'
TOL = 1e-10


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    os.replace(tmp, path)


def array_metadata(arrays):
    return {name: dict(shape=list(value.shape), dtype=str(value.dtype),
                       sha256=hashlib.sha256(value.tobytes(order='C')).hexdigest())
            for name, value in arrays.items()}


def residual(a, b):
    a, b = np.asarray(a), np.asarray(b)
    delta = a-b
    norm = float(np.linalg.norm(b.ravel()))
    maximum = float(np.max(np.abs(delta)))
    scale = max(1.0, float(np.max(np.abs(a))), float(np.max(np.abs(b))))
    return dict(relative_l2=float(np.linalg.norm(delta.ravel())/norm) if norm else None,
                reference_l2=norm, rms=float(np.sqrt(np.mean(np.abs(delta)**2))),
                max_abs=maximum, scale=scale, scaled_max=maximum/scale)


class Stop(RuntimeError):
    def __init__(self, reason, check):
        super().__init__(check)
        self.reason = reason


class Evaluation:
    def __init__(self, output):
        self.output = Path(output)
        self.config = read(CONFIG)
        self.rng = np.random.default_rng(2026)
        self.context = dict(case_id='', N='', q='')
        self.m = dict(task_id='Q1_2B_T001', complete=False, stop_reason=None,
                      checks=[], blocks=[], q_records=[], raw_cache_metadata=[], witnesses=[],
                      solver_calls=0, reused_blocks=0, fits=0, neural_runs=0,
                      source_match=None, gates={}, required_failures=[],
                      gauge=dict(seed=2026, generator='NumPy default_rng / PCG64',
                                 distribution='uniform(0,2*pi)',
                                 order='N32: C0,CX,CY; q=0,+.02,-.02,+.01,-.01,+.005,-.005; C-order (kx,ky,band)',
                                 q0_reuses_same_phase_rotated_base=True))

    def check(self, name, category, value, limit=TOL, *, reason='SOURCE_STOP', details=None, strict=False):
        passed = bool(np.isfinite(value) and (value < limit if strict else value <= limit))
        record = dict(**self.context, name=name, category=category, value=float(value),
                      limit=float(limit), status='PASS' if passed else 'FAIL', details=details)
        self.m['checks'].append(record)
        if not passed:
            self.m['required_failures'].append(record)
            raise Stop(reason, name)

    def compare(self, name, a, b, category='algebra', relative=False, limit=TOL, reason='SOURCE_STOP'):
        r = residual(a, b)
        if relative and r['relative_l2'] is None:
            self.m['required_failures'].append(dict(name=name, reason='zero reference', **self.context))
            raise Stop('ZERO_REFERENCE_STOP', name)
        self.check(name, category, r['relative_l2'] if relative else r['scaled_max'], limit,
                   reason=reason, details=r)
        return r

    def flush(self):
        write(self.output/'metrics.json', self.m)
        fields = ['case_id', 'N', 'q', 'name', 'category', 'value', 'limit', 'status', 'details']
        with (self.output/'checks.csv').open('w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            for record in self.m['checks']:
                row = dict(record)
                row['details'] = json.dumps(row['details'], allow_nan=False)
                writer.writerow(row)
        write(self.output/'raw_cache_manifest.json', self.m['raw_cache_metadata'])
        write(self.output/'witnesses.json', self.m['witnesses'])

    def spectrum(self, solved, x, y, a, b):
        e, u, h = (solved[k] for k in ('energies', 'vectors', 'H'))
        gap = e[..., 1]-e[..., 0]
        r = np.sqrt(np.sin(x)**2+np.sin(y)**2+(3+np.cos(x)+np.cos(y))**2)
        d0 = a*np.sin(x)+b*np.sin(y)
        record = dict(energy_min=e.min(axis=(0, 1)).tolist(), energy_max=e.max(axis=(0, 1)).tolist(),
                      min_gap=float(gap.min()), min_distance_mu=float(np.min(np.abs(e))),
                      occupied_max=float(e[..., 0].max()), empty_min=float(e[..., 1].min()))
        # These gates precede every denominator division, including q=0.
        self.check('direct_gap_safe', 'safety', 0.5-record['min_gap'], 0, reason='UNSAFE_SPECTRUM_STOP', details=record)
        self.check('distance_mu_safe', 'safety', 0.25-record['min_distance_mu'], 0, reason='UNSAFE_SPECTRUM_STOP')
        self.check('insulating_filling', 'safety', max(record['occupied_max'], -record['empty_min']), 0,
                   strict=True, reason='UNSAFE_SPECTRUM_STOP')
        self.compare('eigenvalues_analytic', e, np.stack((d0-r, d0+r), axis=-1))
        self.compare('eigenpair_residual', h@u, u*e[..., None, :])
        self.compare('eigenvector_orthonormality', kernel.dagger(u)@u, np.eye(2))
        self.compare('hamiltonian_reconstruction', (u*e[..., None, :])@kernel.dagger(u), h)
        for name in ('H', 'Jx', 'Jy', 'Hxx', 'Hxy'):
            self.compare(name+'_hermitian', solved[name], kernel.dagger(solved[name]))
        p, q = (kernel.projector(u[..., :, band]) for band in (0, 1))
        for name, mat in (('P', p), ('Q', q)):
            self.compare(name+'_idempotent', mat@mat, mat)
            self.compare(name+'_trace_one', kernel.trace(mat), 1)
            self.compare(name+'_hermitian', mat, kernel.dagger(mat))
        self.compare('projector_completeness', p+q, np.eye(2))
        return record

    def raw_record(self, arrays, q, raw_path=None):
        self.m['raw_cache_metadata'].append(dict(**self.context,
            storage='retained_npz' if raw_path else 'streamed_not_retained',
            path=raw_path.relative_to(ROOT).as_posix() if raw_path else None,
            file_sha256=digest(raw_path) if raw_path else None,
            array_byte_order='C', arrays=array_metadata(arrays),
            explanation='Shifted eigenpairs and F/G were consumed and released; hashes describe actual in-memory arrays.'
                        if raw_path is None else 'Base eigenpairs and ordered F/G retained locally.'))

    def gauge_vectors(self, u):
        phase = self.rng.uniform(0, 2*np.pi, u.shape[:-2]+(2,))
        return u*np.exp(1j*phase)[..., None, :]

    def witness(self, base, direct, n, case):
        spots = [('origin', (n//2, n//2))]
        if case == 'C0':
            spots.append(('derivative_only', (n//2, 3*n//4)))
        for label, index in spots:
            if label == 'origin':
                self.compare('spot_KA_origin', -1j*(direct['Fxy'][index]-direct['Fyx'][index])/direct['gap'][index]**2, -1/50, 'spot')
                if case == 'CY':
                    self.compare('spot_CY_Y_origin', direct['Y_K'][index], -1/2000, 'spot')
            else:
                self.compare('spot_C0_Y_derivative', direct['Y_K'][index], -5/1156, 'spot')
            # Actual already-computed values, with explicit real/imag encoding.
            values = {**base, **direct}
            keys = ['H', 'Jx', 'Jy', 'Hxx', 'Hxy', 'energies', 'vectors', 'P', 'Q', 'Qx',
                    'Fxy', 'Fyx', 'Fpxy', 'Fpyx', 'Gpxy', 'Gpyx', 'gap', 'Y_K']
            self.m['witnesses'].append(dict(case_id=case, N=n, label=label, index=list(index),
                k=[0.0, 0.0 if label=='origin' else float(np.pi/2)],
                values={k:dict(real=np.asarray(values[k][index]).real.tolist(),
                               imag=np.asarray(values[k][index]).imag.tolist()) for k in keys}))

    def block(self, case, n):
        case_id, a, b = case['id'], case['a_tilt'], case['b_tilt']
        self.context = dict(case_id=case_id, N=n, q=0.0)
        cache = WORK/'cache'
        cache.mkdir(exist_ok=True)
        cache_key = f'{case_id}_N{n}'
        record_path = cache/(cache_key+'.json')
        if record_path.exists():
            record = read(record_path)
            if record['calculation_sha256'] != self.calculation_hash:
                raise Stop('INPUT_INTEGRITY_STOP', 'Existing block has different scientific code: '+cache_key)
            for field in ('arrays', 'base_raw'):
                if digest(ROOT/record[field]['path']) != record[field]['sha256']:
                    raise Stop('INPUT_INTEGRITY_STOP', 'Cache bytes changed: '+cache_key)
            self.m['blocks'].append(record['block'])
            self.m['checks'].extend(record['checks'])
            self.m['q_records'].extend(record['q_records'])
            self.m['raw_cache_metadata'].extend(record['raw_cache_metadata'])
            self.m['witnesses'].extend(record['witnesses'])
            if n == 32:
                self.rng.bit_generator.state = record['rng_after']
            self.m['reused_blocks'] += 1
            with np.load(ROOT/record['arrays']['path'], allow_pickle=False) as data:
                saved = {k:data[k] for k in data.files}
            with np.load(ROOT/record['base_raw']['path'], allow_pickle=False) as raw:
                saved['P'] = kernel.projector(raw['vectors'][..., :, 0])
            return saved
        starts = {name:len(self.m[name]) for name in ('checks','q_records','raw_cache_metadata','witnesses')}
        x, y = periodic_grid(n)
        base = kernel.solve(x, y, a, b)
        self.m['solver_calls'] += 1
        spectral = self.spectrum(base, x, y, a, b)
        direct = kernel.direct_derivative(base)
        sums = kernel.spectral_sums(base)
        geo = geometry.evaluate(base['vectors'], 2*np.pi/n)
        diag = diagnostic.evaluate(x, y)
        for key in ('Sx', 'Sy'):
            self.compare(key+'_imaginary', sums[key].imag, 0, 'imaginary')
        self.compare('Sx_control', sums['Sx'], 2*a*np.cos(x))
        self.compare('Sy_control', sums['Sy'], 2*b*np.cos(y))
        for key in ('gxx', 'gxy', 'dgxy', 'Omega'):
            self.compare(key+'_imaginary', geo[key].imag, 0, 'imaginary')
        self.compare('Y_K_imaginary', direct['Y_K'].imag, 0, 'imaginary')
        self.compare('K_A_prime_zero', (direct['Kpxy']-direct['Kpyx'])/2, 0, 'parity')
        self.compare('K_prime_index_interchange', direct['Kpxy'], direct['Kpyx'], 'parity')
        phi = geometry.features(geo, direct['gap'], sums['Sx'].real, sums['Sy'].real)
        phi_diag = np.stack((sums['Sx'].real/direct['gap']*diag['gxy'],
                             sums['Sy'].real/direct['gap']*diag['gxx'], diag['dgxy']), axis=-1)
        ysrc = phi[..., 0]-phi[..., 1]-phi[..., 2]
        ydiag = phi_diag[..., 0]-phi_diag[..., 1]-phi_diag[..., 2]
        # Save partial q0 evidence before decisive source checks.
        saved = dict(kx=x, ky=y, case_id=np.array(case_id), N=np.array(n), gap=direct['gap'],
                     Sx=sums['Sx'].real, Sy=sums['Sy'].real, Y_K=direct['Y_K'],
                     Phi_FD=phi, Phi_diag=phi_diag, Omega_FD=geo['Omega'].real,
                     Omega_diag=diag['Omega'], gxx_FD=geo['gxx'].real, gxy_FD=geo['gxy'].real,
                     gxx_diag=diag['gxx'], gxy_diag=diag['gxy'], Y_src_FD=ysrc, Y_src_diag=ydiag)
        arrays_path = cache/(cache_key+'.npz')
        np.savez_compressed(arrays_path, **saved)
        self.m['partial_block'] = dict(**self.context, arrays_path=arrays_path.relative_to(ROOT).as_posix(), q_complete=[])
        self.compare('Y_K_source_diagnostic', direct['Y_K'], ydiag, 'source', relative=True)
        self.witness(base, direct, n, case_id)
        gauge_base = dict(base)
        gauge_direct = gauge_geo = gauge_phi = None
        if n == 32:
            gauge_base['vectors'] = self.gauge_vectors(base['vectors'])
            gauge_direct = kernel.direct_derivative(gauge_base)
            gauge_geo = geometry.evaluate(gauge_base['vectors'], 2*np.pi/n)
            gs = kernel.spectral_sums(gauge_base)
            gauge_phi = geometry.features(gauge_geo, direct['gap'], gs['Sx'].real, gs['Sy'].real)
            for key in ('P', 'gxx', 'gxy', 'dgxy', 'Omega'):
                self.compare('gauge_'+key, gauge_geo[key], geo[key], 'gauge')
            self.compare('gauge_Y_K', gauge_direct['Y_K'], direct['Y_K'], 'gauge')
            self.compare('gauge_features', gauge_phi, phi, 'gauge')
        gs_by_q, gauge_gs = {}, {}
        for qval in self.config['q_evaluation_values']:
            self.context['q'] = qval
            if qval == 0:
                shifted, qr = base, spectral
            else:
                shifted = kernel.solve(x+qval, y, a, b)
                self.m['solver_calls'] += 1
                qr = self.spectrum(shifted, x+qval, y, a, b)
            midpoint = kernel.matrices(x+qval/2, y, a, b)
            f = kernel.contractions(base['vectors'], shifted['vectors'], midpoint['Jx'], midpoint['Jy'])
            denom = base['energies'][..., 0]-shifted['energies'][..., 1]
            minimum = float(np.min(np.abs(denom)))
            self.check('cross_band_denominator_safe', 'safety', 0.5-minimum, 0, reason='UNSAFE_SPECTRUM_STOP')
            for name in ('xy', 'yx'):
                self.compare('F_'+name+'_amplitude_trace', f['F'+name], f['T'+name])
            self.compare('F_reverse_conjugate', f['Fyx'], f['Fxy'].conj())
            g = dict(Gxy=f['Fxy']/denom**2, Gyx=f['Fyx']/denom**2)
            gs_by_q[qval] = g
            qrecord = dict(**self.context, **qr, minimum_denominator_abs=minimum)
            self.m['q_records'].append(qrecord)
            raw = dict(energies=shifted['energies'], vectors=shifted['vectors'],
                       Fxy=f['Fxy'], Fyx=f['Fyx'], **g)
            raw_path = None
            if qval == 0:
                raw_path = cache/(cache_key+'_base_raw.npz')
                np.savez_compressed(raw_path, **raw)
                base_raw = dict(path=raw_path.relative_to(ROOT).as_posix(), sha256=digest(raw_path))
                k0 = kernel.kernel(g, g)
                saved['KA0'] = k0['KA']
                self.compare('K_A0_curvature', k0['KA'], -diag['Omega'], 'source', relative=True)
                self.compare('K_S0_zero', k0['KS'], 0, 'parity')
            self.raw_record(raw, qval, raw_path)
            if n == 32:
                gu = gauge_base['vectors'] if qval == 0 else self.gauge_vectors(shifted['vectors'])
                gf = kernel.contractions(gauge_base['vectors'], gu, midpoint['Jx'], midpoint['Jy'])
                for name in ('Fxy', 'Fyx', 'Txy', 'Tyx'):
                    self.compare('gauge_'+name, gf[name], f[name], 'gauge')
                gauge_gs[qval] = dict(Gxy=gf['Fxy']/denom**2, Gyx=gf['Fyx']/denom**2)
            self.m['partial_block']['q_complete'].append(qval)
            if qval <= 0:
                # Each signed pair is now present. Check immediately before later q solves.
                kp, km = kernel.kernel(gs_by_q[-qval], gs_by_q[qval]), kernel.kernel(gs_by_q[qval], gs_by_q[-qval])
                self.compare('K_index_q_parity', km['Kyx'], -kp['Kxy'], 'parity')
                self.compare('K_xy_conjugate_q', km['Kxy'], kp['Kxy'].conj(), 'parity')
                self.compare('K_yx_conjugate_q', km['Kyx'], kp['Kyx'].conj(), 'parity')
                self.compare('K_A_even', km['KA'], kp['KA'], 'parity')
                self.compare('K_S_odd', km['KS'], -kp['KS'], 'parity')
                self.compare('K_A_real', kp['KA'].imag, 0, 'parity')
                self.compare('K_S_imaginary', kp['KS'].real, 0, 'parity')
                if n == 32:
                    for sign in (qval,) if qval == 0 else (-qval, qval):
                        kg = kernel.kernel(gauge_gs[sign], gauge_gs[-sign])
                        ko = kernel.kernel(gs_by_q[sign], gs_by_q[-sign])
                        for name in ko:
                            self.compare('gauge_'+name, kg[name], ko[name], 'gauge')
            self.flush()
        self.context['q'] = ''
        ydelta, qerrors = [], []
        for delta in self.config['positive_q_steps']:
            kp = kernel.kernel(gs_by_q[delta], gs_by_q[-delta])
            km = kernel.kernel(gs_by_q[-delta], gs_by_q[delta])
            yd = (kp['KS']-km['KS'])/(2j*delta)
            ydelta.append(yd)
            err = residual(yd, direct['Y_K'])
            if err['relative_l2'] is None:
                raise Stop('ZERO_REFERENCE_STOP', 'Y_K norm is zero')
            qerrors.append(dict(delta=delta, **err))
        saved['Y_delta'] = np.stack(ydelta, axis=-1)
        saved['positive_q_steps'] = np.array(self.config['positive_q_steps'])
        np.savez_compressed(arrays_path, **saved)
        qvalues = [r['relative_l2'] for r in qerrors]
        qorders = [float(np.log2(qvalues[i]/qvalues[i+1])) if qvalues[i+1]>0 and qvalues[i]>0 else None for i in range(2)]
        self.check('finite_q_finest', 'q_accuracy', qvalues[-1], 5e-4, strict=True, reason='CONVERGENCE_STOP')
        self.check('finite_q_decreases', 'q_accuracy', 0 if max(qvalues)<1e-10 or qvalues[0]>qvalues[1]>qvalues[2] else 1,
                   0, reason='CONVERGENCE_STOP', details=dict(errors=qvalues, orders=qorders))
        errors = {name:residual(geo[name], diag[name]) for name in ('gxx','gxy','dgxy','Omega')}
        errors['Y_src_FD'] = residual(ysrc, direct['Y_K'])
        for name, err in errors.items():
            if err['relative_l2'] is None:
                raise Stop('ZERO_REFERENCE_STOP', name)
        block = dict(case_id=case_id, N=n, complete=True, spectral=spectral,
                     q_errors=qerrors, q_orders=qorders, geometry_errors=errors,
                     source_error=residual(direct['Y_K'], ydiag),
                     feature_rms=np.sqrt(np.mean(phi**2,axis=(0,1))).tolist(),
                     arrays=dict(path=arrays_path.relative_to(ROOT).as_posix(), packet_path='arrays/'+arrays_path.name,
                                 sha256=digest(arrays_path), bytes=arrays_path.stat().st_size,
                                 fields=array_metadata(saved)), base_raw=base_raw)
        record = dict(calculation_sha256=self.calculation_hash, block=block,
                      arrays=block['arrays'], base_raw=base_raw, rng_after=self.rng.bit_generator.state,
                      **{name:self.m[name][starts[name]:] for name in starts})
        write(record_path, record)
        self.m['blocks'].append(block)
        self.m.pop('partial_block', None)
        saved['P'] = direct['P']
        self.flush()
        return saved

    def run(self):
        try:
            if os.environ.get('QGEOM_TASK_ID') != 'Q1_2B_T001' or not os.environ.get('QGEOM_ACCOUNTED_RUN'):
                raise Stop('INPUT_INTEGRITY_STOP', 'Use the accounted task runner')
            plan = read(WORK/'evaluation_plan.json')
            self.m['plan_sha256'] = digest(WORK/'evaluation_plan.json')
            self.m['source_sha256'] = plan['code_sha256']
            self.calculation_hash = plan['calculation_sha256']
            for path, expected in {**plan['input_sha256'], **plan['code_sha256']}.items():
                self.check('frozen_'+path, 'preflight', int(digest(ROOT/path)!=expected), 0, reason='INPUT_INTEGRITY_STOP')
            old = read(WORK/'old_file_manifest.json')
            changed_old = [p for p,v in old.items() if p not in plan['mutable_old_paths'] and digest(ROOT/p)!=v['sha256']]
            self.check('old_files_immutable', 'preflight', len(changed_old), 0, reason='INPUT_INTEGRITY_STOP', details=changed_old)
            state = read(ROOT/'workflow/state.json')
            self.check('active_authorized_task', 'preflight', int(state['active_task_id']!='Q1_2B_T001' or 'Q1_2B_T001' not in state['authorized_task_ids']), 0, reason='INPUT_INTEGRITY_STOP')
            write(self.output/'environment.json', dict(python=sys.version, executable=sys.executable,
                numpy=np.__version__, platform=platform.platform(),
                thread_environment={k:os.environ.get(k) for k in plan['thread_environment']},
                memory_target='2 GiB advisory; parent records Windows PeakWorkingSetSize',
                solver='numpy.linalg.eigh', workers=1, ai_usage='unavailable'))
            for name in plan['thread_environment']:
                self.check('thread_cap_'+name, 'preflight', int(os.environ.get(name)!='2'), 0, reason='INPUT_INTEGRITY_STOP')
            for n in self.config['grids']:
                c0 = None
                for case in self.config['model']['cases']:
                    saved = self.block(case, n)
                    self.context = dict(case_id=case['id'], N=n, q='')
                    if c0 is None:
                        c0 = saved
                    else:
                        for key in ('P','gap','gxx_FD','gxy_FD','Omega_FD'):
                            self.compare('scalar_invariance_'+key, saved[key], c0[key], 'scalar')
                        self.compare('scalar_invariance_dgxy', saved['Phi_FD'][...,2], c0['Phi_FD'][...,2], 'scalar')
                        target = saved['Phi_diag'][...,0] if case['id']=='CX' else -saved['Phi_diag'][...,1]
                        self.compare('scalar_Y_difference', saved['Y_K']-c0['Y_K'], target, 'source', relative=True)
                    if n == 128:
                        col = {'C0':2, 'CX':0, 'CY':1}[case['id']]
                        norm = float(np.sqrt(np.mean(saved['Phi_FD'][...,col]**2)))
                        self.check('control_feature_nonzero', 'nontrivial', 1e-8-norm, 0, strict=True,
                                   reason='CONVERGENCE_STOP', details=dict(feature_column=col, rms=norm))
                    project_bytes = sum(p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts)
                    task_bytes = sum(p.stat().st_size for p in WORK.rglob('*') if p.is_file())
                    self.check('task_artifact_bytes', 'storage', task_bytes, 33554432, reason='ARTIFACT_LIMIT_STOP')
                    self.check('project_artifact_bytes', 'storage', project_bytes, 104857600, reason='ARTIFACT_LIMIT_STOP')
                self.flush()
            convergence = []
            for case in self.config['model']['cases']:
                blocks = [r for r in self.m['blocks'] if r['case_id']==case['id']]
                self.context = dict(case_id=case['id'], N=128, q='')
                for name in ('gxx','gxy','dgxy','Omega','Y_src_FD'):
                    errors = [r['geometry_errors'][name]['relative_l2'] for r in blocks]
                    orders = [float(np.log2(errors[i]/errors[i+1])) if errors[i]>0 and errors[i+1]>0 else None for i in range(2)]
                    record = dict(case_id=case['id'], quantity=name, grids=[32,64,128], relative_errors=errors, orders=orders)
                    convergence.append(record)
                    self.check(name+'_grid_decreases', 'grid_accuracy', 0 if max(errors)<1e-10 or errors[0]>errors[1]>errors[2] else 1,
                               0, reason='CONVERGENCE_STOP', details=record)
                    self.check(name+'_grid_finest', 'grid_accuracy', errors[-1], 0.02, strict=True, reason='CONVERGENCE_STOP')
            self.m['grid_convergence'] = convergence
            self.context = dict(case_id='', N='', q='')
            for path, expected in {**plan['input_sha256'], **plan['code_sha256']}.items():
                self.check('post_integrity_'+path, 'integrity', int(digest(ROOT/path)!=expected), 0, reason='INPUT_INTEGRITY_STOP')
            self.m['complete'] = True
            self.m['source_match'] = True
        except Stop as exc:
            self.m['stop_reason'], self.m['failure'] = exc.reason, str(exc)
            if exc.reason=='SOURCE_STOP':
                self.m['source_match'] = False
        except Exception as exc:
            self.m['stop_reason'], self.m['failure'] = 'IMPLEMENTATION_ERROR', repr(exc)
            self.m['traceback'] = traceback.format_exc()
        finally:
            for category in ('preflight','safety','algebra','imaginary','spot','source','parity','gauge','scalar','q_accuracy','grid_accuracy','nontrivial','integrity','storage'):
                checks = [r for r in self.m['checks'] if r['category']==category]
                self.m['gates'][category] = dict(pass_so_far=bool(checks) and all(r['status']=='PASS' for r in checks),
                    coverage_complete=self.m['complete'], checks=len(checks))
            self.m['completed_base_rows'] = sum(r['N']**2 for r in self.m['blocks'])
            self.m['completed_model_grid_blocks'] = len(self.m['blocks'])
            self.m['completed_model_grid_q_blocks'] = len(self.m['q_records'])
            self.m['incomplete_coverage'] = [dict(case_id=c['id'], N=n) for n in (32,64,128) for c in self.config['model']['cases']
                if (c['id'],n) not in {(b['case_id'],b['N']) for b in self.m['blocks']}]
            self.flush()
        return self.m


def evaluate(output):
    return Evaluation(output).run()
