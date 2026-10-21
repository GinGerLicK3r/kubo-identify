"""Read the original T001 zero-signal evidence, without new calculations.

The compact frozen prediction files are included in the Git checkout. This is
an evidence-integrity example, not the later T001R nonzero calibration.
"""
import hashlib
import json
from pathlib import Path
from qgeom.validation.freeze import require_frozen_record

root=Path(__file__).resolve().parents[1]
work=root/'workflow/outbox/QGEOM_BASELINE_NLOM_T001'
freeze=require_frozen_record(work/'PERTURBATIVE_PREDICTION_FREEZE.json')
p=work/'perturbative_predictions.json'
assert hashlib.sha256(p.read_bytes()).hexdigest()==freeze['predictions_sha256']
rows=json.loads(p.read_text(encoding='utf-8'))
selected=[{k:r[k] for k in ['model','polarization','omega','kappa_real','kappa_imag']} for r in rows
          if r['model']=='2x2' and r['ratio']==.27]
print(json.dumps(dict(status='PASS', evidence_status=freeze['status'],
    representation_kind='finite_sample_total',saved_case_count=len(rows),
    new_calculation=False,example=selected),indent=2))
