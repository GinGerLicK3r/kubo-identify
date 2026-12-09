"""Administrative continuation registration; no scientific computations."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1];name='GEOMETRIC_EXPORT'
p=root/'scripts/run_framework_checks.py';text=p.read_text(encoding='utf-8')
if "'GEOMETRIC_EXPORT'" not in text:
    text=text.replace("('GEOMETRIC_COMPLETE'", "('GEOMETRIC_EXPORT','GEOMETRIC_COMPLETE'")
    text=text.replace("dict(GEOMETRIC_COMPLETE=", "dict(GEOMETRIC_EXPORT='scripts/export_geometric_simplification.py',GEOMETRIC_COMPLETE=")
    p.write_text(text,encoding='utf-8')
p=root/'workflow/state.json';state=json.loads(p.read_text(encoding='utf-8'))
assert name not in state['per_task_consumption']
state['per_task_consumption'][name]=dict(status='IMPLEMENTING',task_limit_seconds=150,
    numerical_subprocess_seconds=0,test_commands=0)
state['current_geometric_simplification']['export_task']=name
state['current_geometric_simplification']['export_scope']='Extend verified rules to both remaining saved nonlinear q sectors; exact reversible energy-gap collection and manuscript sign export. No training or Kubo calls.'
p.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
out=root/'workflow/work'/name;out.mkdir(parents=True,exist_ok=True)
(out/'PLAN_FREEZE.json').write_text(json.dumps(state['current_geometric_simplification'],indent=2))
print('Registered',name)
