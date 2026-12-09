"""Administrative publication of saved results; no scientific computation."""
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
p=root/'workflow/state.json';state=json.loads(p.read_text(encoding='utf-8'))
for name,label in [('GEOMETRIC_SIMPLIFY','compare-01'),('GEOMETRIC_COMPLETE','complete-01'),
                   ('GEOMETRIC_EXPORT','export-01'),('GEOMETRIC_ML_VARIANTS','variants-01')]:
    record=json.loads((root/'workflow/work'/name/label/'result.json').read_text())
    assert record['status']=='PASSED'
    state['per_task_consumption'][name]['status']='COMPLETE_READY_FOR_REVIEW'
task=state['current_geometric_simplification']
task.update(status='STAGED_PILOT_COMPLETE_PARTIAL_REDUCTION_NO_ML_ADVANTAGE',
    report='docs/GEOMETRIC_SIMPLIFICATION_RESULTS.txt',
    final_formula_directory='workflow/work/GEOMETRIC_EXPORT/export-01',
    models='Initial MLP pilots followed by actual small transformer, contrastive, and policy-gradient variants; checkpoints frozen before evaluations.',
    ml_evidence='All three recover actual Q1 and match DP on simple graph contraction; no improvement on physical nonlinear expression. Synthetic Q1 completions35/48,37/48,12/48 vs exact linear48/48.',
    geometric_evidence='Q1 exact 3 terms; multiband47->39 with22 trace groups remaining; nonlinear all three sectors transformed with exact source-equivalence checks.',
    remaining='Mixed-sector122 individual-derivative groups and ordered triangles; no complete g/Omega/T basis reduction or new independent Kubo validation.',
    scientific_review='Await user review of partial reduction and negative ML advantage finding.')
p.write_text(json.dumps(state,indent=2)+'\n',encoding='utf-8')
p=root/'AGENTS.md'
note='''\n\n## Geometric simplification pilot completed — 2026-12-01

The user authorized staged two-band, multiband q2 and nonlinear geometric
simplification, with three ML approaches. Read docs/GEOMETRIC_SIMPLIFICATION_RESULTS.txt
and current_geometric_simplification. Four accounted tasks completed with exact
representation checks. Small transformer, contrastive and policy-gradient
models were actually trained; no advantage over strong classical methods was
demonstrated on the physical cases. Preserve all incomplete synthetic results.
Final nonlinear exports use manuscript Q/C signs and swapped band labels;
prefer workflow/work/GEOMETRIC_EXPORT/export-01 over intermediate chart labels.
The mixed sector still has122 groups with individual derivative edges, and
ordered triangles are not the symmetric T tensor. Do not claim a complete
g/Omega/T reduction, new Kubo validation, or an ML-generated physics identity.
The earlier sparse/coefficient studies and their pending review remain intact.
'''
with p.open('a',encoding='utf-8') as stream:stream.write(note)
print('Saved report and completed review state; cumulative seconds',state['cumulative_numerical_subprocess_seconds'])
