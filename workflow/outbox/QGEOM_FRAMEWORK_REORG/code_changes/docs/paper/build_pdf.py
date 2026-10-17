"""Build the physics supplement with native LaTeX; no numerical experiments."""
from pathlib import Path
import json, os, shutil, subprocess
ROOT = Path(__file__).resolve().parents[2]
ART = ROOT / 'artifacts/paper_build'
ART.mkdir(parents=True, exist_ok=True)
OUTPUT = ROOT / 'output/pdf/two_band_kubo_geometry_supplement.pdf'
models = []
for ticket in ('Q1_2B_T005', 'Q1_2B_T006'):
    models += json.loads((ROOT / f'configs/{ticket}.json').read_text(encoding='utf-8-sig'))['models']
names = {'tx':'t_x','ty':'t_y','zx':'z_x','zy':'z_y','zm':'z_m'}
rows = []
for key in ('s','tx','ty','u','v','m','zx','zy','zm','a','b','c'):
    rows.append('$' + names.get(key,key) + '$ & ' + ' & '.join(f'{m[key]:.2f}' for m in models) + r' \\')
parameter_table = (r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrrrr@{}}' + '\n'
    + r'\toprule Parameter & H1 & H2 & H3 & H4 & H5 & H6 & H7 & H8\\\midrule' + '\n'
    + '\n'.join(rows) + '\n' + r'\bottomrule\end{tabular*}' + '\n')
(ART / 'parameter_rows.tex').write_text(parameter_table, encoding='utf-8')
engine = os.environ.get('QGEOM_PDFLATEX') or shutil.which('pdflatex')
if not engine:
    candidate = Path.home() / 'AppData/Local/Programs/MiKTeX/miktex/bin/x64/pdflatex.exe'
    if candidate.is_file(): engine = str(candidate)
if not engine: raise SystemExit('Install LaTeX or set QGEOM_PDFLATEX to pdflatex.')
command = [engine, '-interaction=nonstopmode', '-halt-on-error', '-no-shell-escape',
           '-output-directory=artifacts/paper_build', '-jobname=two_band_kubo_geometry_supplement']
if 'miktex' in engine.lower(): command.append('-disable-installer')
command.append('docs/paper/supplement.tex')
for index in range(2):
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, errors='replace', timeout=120)
    (ART/f'latex_pass_{index+1}.txt').write_text(result.stdout+result.stderr, encoding='utf-8')
    if result.returncode: raise SystemExit(result.stdout[-6000:]+result.stderr[-1000:])
log=(ART/'two_band_kubo_geometry_supplement.log').read_text(encoding='utf-8',errors='replace')
for line in log.splitlines():
    if 'Overfull' in line or 'undefined' in line: print(line)
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(ART/OUTPUT.name,OUTPUT)
print(OUTPUT)
