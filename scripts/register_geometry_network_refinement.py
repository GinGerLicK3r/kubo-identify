"""Administrative continuation registration; preserve first tuning test results."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1];name='Q1_GEOMETRY_NN_REFINE'
p=root/'scripts/run_framework_checks.py';text=p.read_text(encoding='utf-8')
if "'Q1_GEOMETRY_NN_REFINE'" not in text:
    text=text.replace("('Q1_GEOMETRY_NN_TUNE'", "('Q1_GEOMETRY_NN_REFINE','Q1_GEOMETRY_NN_TUNE'")
    text=text.replace("dict(Q1_GEOMETRY_NN_TUNE=", "dict(Q1_GEOMETRY_NN_REFINE='scripts/refine_geometry_network.py',Q1_GEOMETRY_NN_TUNE=")
    p.write_text(text,encoding='utf-8')
p=root/'workflow/state.json';state=json.loads(p.read_text(encoding='utf-8'))
assert name not in state['per_task_consumption']
state['per_task_consumption'][name]=dict(status='IMPLEMENTING',task_limit_seconds=150,numerical_subprocess_seconds=0,test_commands=0)
plan=dict(task_id=name,reason='First tuning validation histories still decrease strongly during final L-BFGS steps; continue all arms equally.',
    max_lbfgs_iterations=1000,per_model_seconds=8,patience_blocks=8,
    selection='validation Kubo response only',fresh_test_texture_seed=1202203,
    fresh_test_momentum_range=[1280,1792],previous_tests_preserved_and_not_reused_for_selection=True,
    starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'])
state['current_geometry_network_tuning']['refinement']=plan
p.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
out=root/'workflow/work'/name;out.mkdir(parents=True,exist_ok=True)
(out/'PLAN_FREEZE.json').write_text(json.dumps(plan,indent=2),encoding='utf-8')
print('Registered',name)
