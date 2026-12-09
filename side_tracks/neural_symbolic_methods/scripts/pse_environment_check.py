"""Accounted dependency/import check, no fitting."""
import sys,json,os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'tmp/pse_deps'),str(ROOT/'tmp/neural_sr_deps'),str(ROOT/'tmp/PSE')]
import torch,numpy,symengine,deap,numba,sklearn
from model.regressor import PSRN_Regressor
torch.set_num_threads(2)
r={'torch':torch.__version__,'numpy':numpy.__version__,'numba':numba.__version__,'cuda_available':torch.cuda.is_available(),'PSE_import':'PASS'}
Path(os.environ['QGEOM_OUTPUT_DIR'],'environment.json').write_text(json.dumps(r,indent=2))
print(json.dumps(r))
