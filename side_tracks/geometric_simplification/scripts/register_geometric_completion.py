"""Administrative registration; no scientific work."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1];name='GEOMETRIC_COMPLETE'
p=root/'scripts/run_framework_checks.py';text=p.read_text(encoding='utf-8')
if "'GEOMETRIC_COMPLETE'" not in text:
    text=text.replace("('GEOMETRIC_SIMPLIFY'", "('GEOMETRIC_COMPLETE','GEOMETRIC_SIMPLIFY'")
    text=text.replace("dict(GEOMETRIC_SIMPLIFY=", "dict(GEOMETRIC_COMPLETE='scripts/complete_geometric_simplification.py',GEOMETRIC_SIMPLIFY=")
    p.write_text(text,encoding='utf-8')
p=root/'workflow/state.json';state=json.loads(p.read_text(encoding='utf-8'))
assert name not in state['per_task_consumption']
state['per_task_consumption'][name]=dict(status='IMPLEMENTING',task_limit_seconds=120,
    numerical_subprocess_seconds=0,test_commands=0)
state['current_geometric_simplification']['followup_task']=name
state['current_geometric_simplification']['followup_scope']='Exact linear algebra baseline; reverse Leibniz; quantum connection and manuscript convention verification. No new neural training.'
p.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
out=root/'workflow/work'/name;out.mkdir(parents=True,exist_ok=True)
(out/'PLAN_FREEZE.json').write_text(json.dumps(state['current_geometric_simplification'],indent=2))
print('Registered',name)
