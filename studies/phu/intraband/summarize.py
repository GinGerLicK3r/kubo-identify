"""Tables for docs/results/phu_phase2.md (python summarize.py > results/summary.md)."""
import json
from fractions import Fraction
from common import HERE

print('| Target | Library cols | Method | Terms (pruned) | Validation (pruned) | Held-out max: pruned / primary / control | max dev p/q, q ≤ 4000 | Control Δ^±1 weight | LASSO supports along path |')
print('|---|---|---|---|---|---|---|---|---|')
for n in range(5):
    r = json.loads((HERE/'results'/f'fit_n{n}.json').read_text())
    for target in [t for t in r['fits'] if '|' not in t] + sorted({t.split('|')[0] for t in r['fits'] if '|' in t}):
        if target in r['fits'] and r['fits'][target].get('identically_zero'):
            print(f"| {target} | — | identically zero | 0 | — | — | — | — | — |")
            continue
        m, c = r['fits'][f'{target}|main'], r['fits'][f'{target}|control']
        sel = m['pruned']['selected']
        held = [max(row[f'{target}|{k}'] for row in r['heldout'].values()) for k in ('pruned', 'main', 'control') if f'{target}|{k}' in next(iter(r['heldout'].values()))]
        dev = max(abs(float(t['coefficient'])-float(Fraction(float(t['coefficient'])).limit_denominator(4000))) for t in sel['terms'].values())
        w = c.get('full_ols_weight_by_power', {})
        path = ', '.join(str(p['size']) for p in m['lasso_path']) if m['lasso_path'] else 'LASSO not used (fails KKT)'
        print(f"| {target} | {m['columns']} | {m.get('method', 'discover_formula')} | {len(sel['terms'])} | {sel['validation']:.1e} | "
              + ' / '.join(f'{h:.1e}' for h in held) + f" | {dev:.1e} | {max(w.get('-1', 0), w.get('1', 0)):.0e} | {path} |")
a = json.loads((HERE/'results'/'assembly_check.json').read_text())
print('\n| Laurent channel | assembled vs exact, max over 12 models (pruned / primary) |')
print('|---|---|')
for key in ('A,-2', 'A,0', 'A,2', 'S,-1', 'S,1', 'xx,-1', 'xx,1', 'yy,-1', 'yy,1'):
    vals = [max(row['relative_error'][key] for row in a[v].values()) for v in ('pruned', 'main')]
    print(f'| {key} | {vals[0]:.1e} / {vals[1]:.1e} |')
