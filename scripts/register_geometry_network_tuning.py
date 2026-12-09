"""Administrative registration of newly authorized neural fine-tuning."""
import hashlib
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1];name='Q1_GEOMETRY_NN_TUNE'
p=root/'scripts/run_framework_checks.py';text=p.read_text(encoding='utf-8')
if "'Q1_GEOMETRY_NN_TUNE'" not in text:
    text=text.replace("('GEOMETRIC_ML_VARIANTS'", "('Q1_GEOMETRY_NN_TUNE','GEOMETRIC_ML_VARIANTS'")
    text=text.replace("dict(GEOMETRIC_ML_VARIANTS=", "dict(Q1_GEOMETRY_NN_TUNE='scripts/tune_geometry_network.py',GEOMETRIC_ML_VARIANTS=")
    p.write_text(text,encoding='utf-8')
p=root/'workflow/state.json';state=json.loads(p.read_text(encoding='utf-8'))
assert name not in state['per_task_consumption']
state['per_task_consumption'][name]=dict(status='IMPLEMENTING',task_limit_seconds=240,
    numerical_subprocess_seconds=0,test_commands=0)
plan=dict(task_id=name,user_authorization='Fine-tune geometry-aware network; more layers and better ML techniques.',
    scope='Canonical reduced two-band Q1 coefficient network; preserve sparse baseline and all old models.',
    project_ceiling_unchanged=state['project_numerical_ceiling_seconds'],
    starting_cumulative_seconds=state['cumulative_numerical_subprocess_seconds'],
    seeds=[1202101,1202102],arms=['2x32tanh','4x19tanh','2x32SiLU','2x64tanh','residual32','2x32tomography','warm originalMLP'],
    training='1000 Adam steps with cosine decay, gradient clipping, then at most80LBFGS iterations;10sec perfit; equaldata/optimizerbudget',
    selection='Validation Kubo response only; all models frozen before fresh test labels or source coefficient scores.',
    test='Eight fresh textures; disjoint momenta; in-domain and lower/higher gap-scale profiles; independent scalar tilts.',
    no_analytic_coefficient_teacher=True,no_inverse_gap_feature=True,
    source_hashes={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
        [root/'scripts/tune_geometry_network.py',root/'scripts/geometry_nn_tuning_data.py',root/'scripts/geometry_nn_tuning_models.py']})
state['current_geometry_network_tuning']=plan
p.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
out=root/'workflow/work'/name;out.mkdir(parents=True,exist_ok=True)
(out/'PLAN_FREEZE.json').write_text(json.dumps(plan,indent=2),encoding='utf-8')
print('Registered',name,'remaining project seconds',state['project_numerical_ceiling_seconds']-state['cumulative_numerical_subprocess_seconds'])
