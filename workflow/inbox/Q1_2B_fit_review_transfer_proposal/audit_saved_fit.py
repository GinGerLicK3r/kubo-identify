"""Audit supplied arrays and frozen coefficients only; no physics, fit, or optimizer.
Usage: python audit_saved_fit.py --data-dir /mnt/data --output-dir <directory>
Does not import any delivered research modules or change local project evidence.
"""
import argparse, csv, hashlib, io, json, zipfile
from pathlib import Path
from decimal import Decimal
import numpy as np


def sha(b): return hashlib.sha256(b).hexdigest()
def ahash(a): return sha(a.tobytes(order='C'))
def js(z,p): return json.loads(z.read(p))
def text(z,p): return z.read(p).decode('utf-8-sig')
def rows(z,p): return list(csv.DictReader(io.StringIO(text(z,p))))
def save_csv(p, data):
    if not data: return
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
def errors(p,y):
    e=p-y; n=float(np.linalg.norm(y)); assert n>0
    return dict(relative_l2=float(np.linalg.norm(e)/n), absolute_rms=float(np.sqrt(np.mean(abs(e)**2))),
                maximum_absolute=float(np.max(abs(e))), label_l2=n, label_rms=float(np.sqrt(np.mean(abs(y)**2))),
                mse=float(np.mean(abs(e)**2)),rows=y.size)

def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    p1=root/'Q1_2B_T001_return.zip';p2=root/'Q1_2B_T002_return.zip'
    z1=zipfile.ZipFile(p1); z2=zipfile.ZipFile(p2); pr='Q1_2B_T002/'
    assert z1.testzip() is None and z2.testzip() is None
    audit=dict(task_id='Q1_2B_T002',review_date='2026-10-15',archive_sha256=sha(p2.read_bytes()),
               archive_bytes=p2.stat().st_size,T001_archive_sha256=sha(p1.read_bytes()),
               no_physics_run=True,no_fit_performed=True,no_delivered_code_executed=True)
    manifest=js(z2,pr+'MANIFEST.json')['files']
    for name,v in manifest.items():
        b=z2.read(pr+name); assert len(b)==v['bytes'] and sha(b)==v['sha256'],name
    assert set(z2.namelist())=={pr+p for p in manifest}|{pr+'MANIFEST.json'}
    audit['payload_hashes_verified']=len(manifest)
    prov=js(z2,pr+'provenance.json');plan=js(z2,pr+'fit_plan.json');freeze=js(z2,pr+'FIT_FREEZE.json')
    assert prov['T001_archive_sha256']==audit['T001_archive_sha256']
    for field,name in [('ticket_sha256','incoming_review/Q1_2B_T002.md'),('plan_sha256','fit_plan.json'),
                       ('fit_freeze_sha256','FIT_FREEZE.json'),('inputs_manifest_sha256','incoming_review/INPUTS.json')]:
        assert sha(z2.read(pr+name))==prov[field]
    for name,h in prov['code_sha256'].items(): assert sha(z2.read(pr+'executed_source/'+name))==h,name
    audit['executed_code_hashes_verified']=len(prov['code_sha256'])
    # Match the delivered incoming ticket/context to the previously issued handoff archive.
    prior=zipfile.ZipFile(root/'Q1_2B_review_fit_proposal.zip')
    prior_count=0
    for name in prior.namelist():
        if name.endswith('/'):continue
        rel=name.split('/',1)[1] if name.startswith('Q1_2B_review_fit_proposal/') else name
        assert prior.read(name)==z2.read(pr+'incoming_review/'+rel),rel
        prior_count+=1
    audit['unchanged_incoming_review_files']=prior_count
    inputs=js(z2,pr+'incoming_review/INPUTS.json');cases=inputs['expected_case_order'];assert cases==['C0','CX','CY']
    data={};fields=0
    for item in inputs['arrays']:
        b=z1.read('Q1_2B_T001/'+item['return_packet_path'])
        assert sha(b)==item['sha256'] and len(b)==item['bytes']
        with np.load(io.BytesIO(b),allow_pickle=False) as a:
            assert set(a.files)==set(item['fields'])
            d={key:a[key].copy() for key in a.files}
            for key,v in item['fields'].items():
                assert list(d[key].shape)==v['shape'] and str(d[key].dtype)==v['dtype'] and ahash(d[key])==v['sha256'],(item['case_id'],key)
                fields+=1
        assert str(d['case_id'])==item['case_id'] and int(d['N'])==item['N']
        data[(item['N'],item['case_id'])]=d
    audit.update(input_files_verified=len(data),input_fields_verified=fields)
    x={n:np.concatenate([data[n,c]['Phi_FD'].reshape(-1,3) for c in cases]) for n in (32,64,128)}
    xd={n:np.concatenate([data[n,c]['Phi_diag'].reshape(-1,3) for c in cases]) for n in x}
    y={n:np.concatenate([data[n,c]['Y_K'].reshape(-1) for c in cases]) for n in x}
    fitmap={f['fit_id']:f for f in freeze['fits']}
    expected=['FULL_N128','FULL_N64','FULL_N32','DROP_PHI1_N128','DROP_PHI2_N128','DROP_PHI3_N128']
    assert freeze['fit_order']==expected and freeze['primary_fit_id']=='FULL_N128'
    assert freeze['plan_sha256']==sha(z2.read(pr+'fit_plan.json'))
    opt=[];cond=[]
    for f in freeze['fits']:
        n=f['N']; xx=x[n];yy=y[n]; cols=f['columns'];d=np.sqrt(np.mean(xx**2,axis=0));
        beta=np.array(f['beta']);b=np.array(f['scaled_coefficients']);z=xx[:,cols]/d[cols]
        assert np.allclose(d,f['scales'],rtol=1e-14,atol=0)
        assert np.allclose(beta[cols],b/d[cols],rtol=1e-14,atol=0)
        assert all(beta[j]==0 for j in set(range(3))-set(cols))
        assert ahash(xx)==f['fingerprint']['X_sha256'] and ahash(yy.real.copy())==f['fingerprint']['y_real_sha256']
        pred=xx@beta;predscaled=z@b
        restoration=float(np.linalg.norm(pred-predscaled)/np.linalg.norm(yy.real))
        station=float(np.linalg.norm(z.T@(predscaled-yy.real))/(np.linalg.norm(z)*(np.linalg.norm(predscaled)+np.linalg.norm(yy.real))))
        # With full-rank convex OLS, stationarity verifies the supplied optimum without refitting.
        gram=z.T@z/len(yy); gram_res=float(np.linalg.norm(gram-np.eye(len(cols)),ord=np.inf))
        assert gram_res<1e-10 and f['rank']==len(cols)
        assert np.allclose(f['scaled_singular_values'],np.sqrt(len(yy)),rtol=1e-12,atol=0)
        assert restoration<=1e-10 and station<=1e-10
        assert np.isclose(float(np.mean((pred-yy.real)**2)),f['objective_mse'],rtol=1e-12,atol=1e-24)
        opt.append(dict(fit_id=f['fit_id'],N=n,A=beta[0],B=beta[1],C=beta[2],
              rank=f['rank'],restoration=restoration,stationarity=station,normalized_gram_to_identity=gram_res,
              objective_mse=float(np.mean((pred-yy.real)**2)),max_abs_source_coefficient_error=float(max(abs(beta-np.array([1,-1,-1]))))))
    metrics=js(z2,pr+'metrics.json')
    for d in metrics['conditioning']:
        n=d['N'];rms=np.sqrt(np.mean(x[n]**2,axis=0));rawsv=np.sort(rms)[::-1]*np.sqrt(len(x[n]))
        # Orthogonal columns already independently verified above: singular values = column norms.
        assert np.allclose(rawsv,d['raw_singular_values'],rtol=1e-12,atol=0)
        cond.append(dict(N=n,raw_condition=float(max(rms)/min(rms)),scaled_gram_max_deviation=float(np.max(abs((x[n]/rms).T@(x[n]/rms)/len(x[n])-np.eye(3))))))
    pin=js(z2,pr+'prediction_index.json');saved=np.load(io.BytesIO(z2.read(pr+'predictions.npz')),allow_pickle=False)
    assert set(saved.files)==set(pin['arrays']); max_pred=0.;total=0; recpred={};auditpred=[]
    for key,spec in pin['arrays'].items():
        n=spec['N'];feat=x[n] if spec['feature_field']=='Phi_FD' else xd[n]
        beta=np.array([1,-1,-1]) if spec['fit_id']=='SOURCE' else np.array(fitmap[spec['fit_id']]['beta'])
        pred=feat@beta;arr=saved[key];assert ahash(arr)==spec['sha256']
        assert list(arr.shape)==spec['shape'] and str(arr.dtype)==spec['dtype']
        err=float(np.max(abs(arr-pred))); rel=float(np.linalg.norm(arr-pred)/np.linalg.norm(y[n]))
        assert rel<1e-12; max_pred=max(max_pred,err);total+=pred.size;recpred[key]=pred
        auditpred.append(dict(prediction_key=key,N=n,values=pred.size,max_abs_reconstruction_error=err,normalized_reconstruction_error=rel))
    ev=rows(z2,pr+'evaluations.csv');reev=[];max_metric=0.;keys=set()
    for v in ev:
        n=int(v['N']);s,t=int(v['start']),int(v['stop']);key=v['prediction_key']
        identity=(v['category'],v['fit_id'],n,v['case_id']);assert identity not in keys;keys.add(identity)
        if v['case_id']=='POOLED':assert s==0 and t==3*n*n
        else:assert s==cases.index(v['case_id'])*n*n and t==s+n*n
        e=errors(recpred[key][s:t],y[n][s:t])
        for k,value in e.items():
            assert np.isclose(value,float(v[k]),rtol=3e-11,atol=1e-18),(identity,k,value,v[k])
            max_metric=max(max_metric,abs(value-float(v[k])))
        reev.append(dict(category=v['category'],fit_id=v['fit_id'],N=n,case_id=v['case_id'],**e))
    assert len(ev)==57
    own={(v['fit_id'],v['case_id']):v for v in reev if v['category']=='own_grid_calibration'}
    primary=own['FULL_N128','POOLED'];absrows=[]
    for ab in rows(z2,pr+'ablations.csv'):
        red=own[ab['fit_id'],'POOLED'];diff=red['mse']-primary['mse'];assert diff>=-float(ab['rounding_tolerance'])
        assert np.isclose(diff,float(ab['mse_increase']),rtol=1e-12,atol=1e-20)
        absrows.append(dict(fit_id=ab['fit_id'],pooled_relative_l2=red['relative_l2'],mse=red['mse'],mse_increase=diff,
                            C0_relative_l2=own[ab['fit_id'],'C0']['relative_l2'],CX_relative_l2=own[ab['fit_id'],'CX']['relative_l2'],CY_relative_l2=own[ab['fit_id'],'CY']['relative_l2']))
    # All reported gates, source/primary target logic, frozen coefficients and event order.
    checks=rows(z2,pr+'checks.csv');assert len(checks)==415 and all(c['status']=='PASS' for c in checks)
    assert metrics['complete'] and metrics['actual_fit_calls']==6 and metrics['actual_unscaled_svd_calls']==3 and metrics['new_physics_evaluations']==0
    for f in metrics['fits']:
        orig=fitmap[f['fit_id']];assert all(f[k]==v for k,v in orig.items())
    events=[json.loads(l) for l in text(z2,pr+'fit_events.jsonl').splitlines()]
    starts=[e['fit_id'] for e in events if e['event']=='FIT_STARTED'];assert starts==expected
    assert [e['fit_id'] for e in events if e['event']=='FIT_COMPLETED']==expected
    fidx=next(i for i,e in enumerate(events) if e['event']=='FIT_FREEZE_CREATED');didx=next(i for i,e in enumerate(events) if e['event']=='POST_FREEZE_DIAGNOSTICS_STARTED')
    assert fidx<didx and all(i<fidx for i,e in enumerate(events) if e['event']=='FIT_COMPLETED')
    assert events[fidx]['sha256']==sha(z2.read(pr+'FIT_FREEZE.json'))
    assert all(events[i]['utc']<=events[i+1]['utc'] for i in range(len(events)-1))
    call=js(z2,pr+'call_audit.json');assert len(call['lstsq_calls'])==6 and len(call['unscaled_svd_calls'])==3 and not call['forbidden_calls'] and not call['physics_import_attempts']
    # Ledger prefix, prior return identity, complete STARTED/terminal pairs and totals.
    before=z2.read(pr+'before/workflow/budget_ledger.csv');after=z2.read(pr+'budget_ledger_after.csv');assert after.startswith(before)
    assert before==z1.read('Q1_2B_T001/budget_ledger_after.csv')
    led=rows(z2,pr+'budget_ledger_after.csv');ids={v['command_id'] for v in led};term=[]
    for cid in ids:
        pair=[v for v in led if v['command_id']==cid]
        assert len(pair)==2 and sum(v['status']=='STARTED' for v in pair)==1
        term.extend(v for v in pair if v['status']!='STARTED')
    total_time=sum((Decimal(v['elapsed_seconds']) for v in term),Decimal(0));tasktime=sum((Decimal(v['elapsed_seconds']) for v in term if v['task_id']=='Q1_2B_T002'),Decimal(0))
    state=js(z2,pr+'state_after.json');state_before=js(z2,pr+'before/workflow/state.json')
    assert z2.read(pr+'before/workflow/state.json')==z1.read('Q1_2B_T001/state_after.json')
    assert abs(float(total_time)-state['cumulative_numerical_subprocess_seconds'])<1e-8
    assert state['accepted_checkpoints']==state_before['accepted_checkpoints']
    assert state['final_test_exposure']==state_before['final_test_exposure']
    assert state['branches']['Q1_2B']['accepted_stages']==[1]
    audit.update(prediction_vectors_reconstructed=len(saved.files),prediction_values_reconstructed=total,
                 maximum_absolute_prediction_mismatch=max_pred,evaluation_records_recalculated=len(reev),
                 recorded_checks_passed=len(checks),fits_verified_by_stationarity=6,
                 max_stationarity=max(d['stationarity'] for d in opt),max_restoration=max(d['restoration'] for d in opt),
                 max_scaled_gram_deviation=max(d['normalized_gram_to_identity'] for d in opt),
                 event_freeze_order_verified=True,ledger_complete_commands=len(ids),ledger_prefix_preserved=True,
                 task_seconds=str(tasktime),project_seconds=str(total_time),
                 primary_beta=fitmap['FULL_N128']['beta'],primary_mse=primary['mse'],primary_pooled_relative_l2=primary['relative_l2'],
                 primary_max_case_relative_l2=max(own['FULL_N128',c]['relative_l2'] for c in cases),
                 primary_max_coefficient_error=opt[0]['max_abs_source_coefficient_error'],
                 source_targets_pass=(opt[0]['max_abs_source_coefficient_error']<.05 and max(own['FULL_N128',c]['relative_l2'] for c in cases)<.02),
                 state_version=state['state_version'],previous_test_exposure_preserved=True,
                 caveats=['Local code and control-runner inspected, not executed online.',
                          'All 949 live unchanged-file assertions are local records; only the supplied manifest/context/source/array evidence was independently available.',
                          'Final delivery sidecar is outside ZIP and not supplied; ZIP size, hash, CRC and member hashes were checked independently.',
                          'No generalization to new geometries has been tested in this task.'])
    save_csv(out/'recalculated_coefficients_and_optimality.csv',opt);save_csv(out/'recalculated_conditioning.csv',cond)
    save_csv(out/'reconstructed_predictions.csv',auditpred);save_csv(out/'recalculated_errors.csv',reev);save_csv(out/'recalculated_ablations.csv',absrows)
    (out/'Q1_2B_T002_REVIEW_AUDIT.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))
    print('\nCOEFFICIENTS AND OPTIMALITY:')
    for r in opt: print(json.dumps(r))
    print('\nABLATIONS:')
    for r in absrows: print(json.dumps(r))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--data-dir',type=Path,default=Path('/mnt/data'));a.add_argument('--output-dir',type=Path,required=True);v=a.parse_args();main(v.data_dir,v.output_dir)
