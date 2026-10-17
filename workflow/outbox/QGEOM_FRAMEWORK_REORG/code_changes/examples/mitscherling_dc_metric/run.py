"""Run the prepared, individually authorized ticket through the budget runner.

Completed stages are reused. The runner rejects unauthorized, repeated, or
post-exposure calculations. This wrapper does not change the scientific design.
"""
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[2]
TASK='MITS_DC_T001'
def main():
    path=ROOT/'workflow/work'/TASK/'scientific_state.json'
    state=json.loads(path.read_text()) if path.exists() else {}
    for phase in ('preflight','data','fit','final'):
        if phase in state.get('completed_stages',[]):continue
        subprocess.run([sys.executable,'-B',str(ROOT/'scripts/run_task.py'),'--task',TASK,'--phase',phase],cwd=ROOT,check=True)
        state=json.loads(path.read_text())
    print(state['regression']['claim'])
    print(state['regression']['formula'])

if __name__=='__main__':main()
