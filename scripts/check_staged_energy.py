"""Correct the spectrum mismatch and check the same frozen terms on a second test."""
import json
from pathlib import Path
from run_staged_energy import cfg,data,score,order,out

frozen=json.loads(Path("workflow/work/Q1_STAGED_ENERGY/train-01/frozen.json").read_text())
scores={}
for tag,tilt,r,seed,ids in [
    ("corrected",[.19,-.11,.065],[1.72,.12,.19,-.06],87093,order[320:832]),
    ("fresh",[.13,-.18,.095],[1.88,.21,-.11,.095],87094,order[832:1344])]:
    config=dict(cfg,spectrum=dict(cfg["spectrum"],tilt=tilt),r_coefficients=r)
    test=data([.51,1.76],6,seed,ids,config)
    scores[tag]=score(test,frozen["stages"],frozen["chosen"])
    assert scores[tag][1]["weight_pct"]<1e-9
(out/"scores.json").write_text(json.dumps(scores,indent=2))
print(scores)
