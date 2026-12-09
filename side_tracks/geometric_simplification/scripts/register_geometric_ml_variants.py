"""Administrative continuation registration only."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1];name='GEOMETRIC_ML_VARIANTS'
p=root/'scripts/run_framework_checks.py';text=p.read_text(encoding='utf-8')
if "'GEOMETRIC_ML_VARIANTS'" not in text:
    text=text.replace("('GEOMETRIC_EXPORT'", "('GEOMETRIC_ML_VARIANTS','GEOMETRIC_EXPORT'")
    text=text.replace("dict(GEOMETRIC_EXPORT=", "dict(GEOMETRIC_ML_VARIANTS='scripts/compare_geometric_ml_variants.py',GEOMETRIC_EXPORT=")
    p.write_text(text,encoding='utf-8')
p=root/'workflow/state.json';state=json.loads(p.read_text(encoding='utf-8'))
assert name not in state['per_task_consumption']
state['per_task_consumption'][name]=dict(status='IMPLEMENTING',task_limit_seconds=260,
    numerical_subprocess_seconds=0,test_commands=0)
state['current_geometric_simplification']['ml_variant_task']=name
state['current_geometric_simplification']['ml_variant_scope']='Explicit small transformer, contrastive candidate-group ranking, and REINFORCE pilots with fixed rules, synthetic training, frozen physical expressions, and exact verification.'
p.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
out=root/'workflow/work'/name;out.mkdir(parents=True,exist_ok=True)
(out/'PLAN_FREEZE.json').write_text(json.dumps(state['current_geometric_simplification'],indent=2))
print('Registered',name)
