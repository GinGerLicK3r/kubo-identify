"""Display the completed DC library result without rerunning its experiment.

The published metrics are sufficient; ignored workflow/work caches are not
required. Scientific execution remains in the separately authorized task runner.
"""
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
TASK='MITS_DC_T001'
def main():
    path=ROOT/'workflow/outbox'/TASK/'metrics.json'
    state=json.loads(path.read_text(encoding='utf-8'))
    print(state['regression']['claim'])
    print(state['regression']['formula'])

if __name__=='__main__':main()
