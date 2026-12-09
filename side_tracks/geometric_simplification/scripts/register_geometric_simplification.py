"""Administrative task registration only; performs no scientific computation."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
name='GEOMETRIC_SIMPLIFY'
runner=root/'scripts/run_framework_checks.py'
text=runner.read_text(encoding='utf-8')
if "'GEOMETRIC_SIMPLIFY'" not in text:
    text=text.replace("('PSE_SYMQ_REPORT'", "('GEOMETRIC_SIMPLIFY','PSE_SYMQ_REPORT'")
    text=text.replace("dict(PSE_SYMQ_REPORT=", "dict(GEOMETRIC_SIMPLIFY='scripts/run_geometric_simplification.py',PSE_SYMQ_REPORT=")
    runner.write_text(text,encoding='utf-8')
statepath=root/'workflow/state.json'
state=json.loads(statepath.read_text(encoding='utf-8'))
if name in state['per_task_consumption']:
    raise RuntimeError('Already registered; preserve task state')
state['per_task_consumption'][name]=dict(status='IMPLEMENTING',task_limit_seconds=300,
    numerical_subprocess_seconds=0,test_commands=0)
state['current_geometric_simplification']=dict(task_id=name,
    authorization='User requests two-band then multiband q2 then nonlinear simplification, with classical and learned comparisons.',
    ceiling_unchanged=state['project_numerical_ceiling_seconds'],
    starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
    gates='Exact Q1 identity, then exact equality to reconstructed multiband source, then nonlinear source equivalence.',
    heldout='Physical expressions excluded from synthetic policy training; historically exposed, not newly unseen physics.',
    models='Small supervised MLP rewrite scorers, not reproductions of published transformer/RL systems.',
    no_slide_edits=True)
statepath.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
freeze=root/'workflow/work'/name/'PLAN_FREEZE.json'
freeze.parent.mkdir(parents=True,exist_ok=True)
freeze.write_text(json.dumps(state['current_geometric_simplification'],indent=2),encoding='utf-8')
print('Registered',name,'remaining project seconds',state['project_numerical_ceiling_seconds']-state['cumulative_numerical_subprocess_seconds'])
