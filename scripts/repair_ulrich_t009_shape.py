"""Record the single permitted T009 shape repair; preserve original evidence."""
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'workflow/work/ULRICH_NLHE_T009'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def main():
    path=WORK/'REPAIR_01_FREEZE.json';assert not path.exists()
    metrics=read(WORK/'metrics.json');stop=read(WORK/'STOP.json')
    assert metrics['raw_vector_calls']==0 and metrics['completed_batches']==[]
    assert stop['status']=='IMPLEMENTATION_BLOCKED' and 'broadcast together with shapes (1,64) (2,)' in stop['error']
    original=read(WORK/'T009_GEOMETRY_PLAN_FREEZE.json')['payload']['source_hashes']
    batch=WORK/'batches/LOCAL_anchor0'
    assert not list(batch.glob('raw_*')) and not (batch/'PREDICTION_FREEZE.json').exists()
    payload=dict(task_id='ULRICH_NLHE_T009',utc=datetime.now(timezone.utc).isoformat(),repair_cycle=1,
        diagnosis='predict_factored coordinate_matrix expects one-dimensional coordinates. Flatten leading offset/local axes, evaluate unchanged model, and restore axes.',
        original_stop_sha256=sha(WORK/'STOP.json'),original_plan_sha256=sha(WORK/'T009_GEOMETRY_PLAN_FREEZE.json'),
        original_source_hashes=original,repaired_source_hashes={name:sha(ROOT/name) for name in original},
        resume_batch='LOCAL_anchor0',saved_batch_hashes={p.name:sha(p) for p in batch.iterdir() if p.is_file()},
        reuse_geometry=True,new_raw_calls_before_repair=0,no_scientific_settings_changed=True,
        no_more_repairs=True,authorization='Ticket section 2: one diagnosed implementation repair within the same budget')
    digest=hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
    save(path,dict(schema_version=1,kind='frozen_design',sha256=digest,payload=payload))
    state=read(ROOT/'workflow/state.json');task=state['per_task_consumption']['ULRICH_NLHE_T009']
    assert task['repair_cycles_consumed']==0
    task['repair_cycles_consumed']=1
    state['current_ulrich_geometry_task']['repair_authorization']='workflow/work/ULRICH_NLHE_T009/REPAIR_01_FREEZE.json'
    save(ROOT/'workflow/state.json',state)
    metrics['status']='IMPLEMENTING';metrics['repair_cycles_consumed']=1
    save(WORK/'metrics.json',metrics)
    print(json.dumps(dict(repair_cycle=1,preserved_stop_sha256=payload['original_stop_sha256'],
        raw_calls=0,saved_geometry_reused=True,budget_not_reset=True)))

if __name__=='__main__':main()
