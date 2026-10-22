"""Tables for docs/results/phu_phase1b.md from results/identities.json (python summarize.py > results/summary.md)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE/'results'/'identities.json').read_text())['models']
TWO2 = [n for n, m in R.items() if m['family'] == 'two-band 2D']
TWO3 = [n for n, m in R.items() if m['family'] == 'two-band 3D']
EMB = [n for n, m in R.items() if m['family'].startswith('embedding')]
f = lambda x: '—' if x is None else ('n/a' if isinstance(x, str) else f'{x:.1e}')


def comp_max(names, key, comp):
    vals = [R[n]['identities'][key]['components'].get(comp) for n in names if key in R[n]['identities']
            and isinstance(R[n]['identities'][key].get('components'), dict) and comp in R[n]['identities'][key]['components']]
    vals = [v for v in vals if isinstance(v, float)]
    return max(vals) if vals else None


comps = list(R['H1']['identities']['I4']['components'])
print('### Per component, 2D (max over models)\n')
keys = [('I4', 'I4'), ('I1', 'I1'), ('L10', 'L10'), ('L11', 'L11'), ('M10', 'Eq. (10) printed'), ('M10_minus_C', 'Eq. (10) − C'),
        ('M11', 'Eq. (11) printed'), ('M11_plus_Ct', 'Eq. (11) + C̃'), ('Q4a', 'Q.4 Λ form'), ('Q4b', 'Q.4 Λ̃ form')]
for fam, names in (('two-band (14 models)', TWO2), ('embedding checks (4 models)', EMB)):
    print(f'**{fam}**\n')
    print('| Component (a, ijk) | '+' | '.join(k[1] for k in keys)+' |')
    print('|---|'+'---|'*len(keys))
    for c in comps:
        print(f'| {c} | '+' | '.join(f(comp_max(names, k, c)) for k, _ in keys)+' |')
    print()
print('### 3D two-band models (max over 30 components)\n')
print('| Model | I4 | I1 | Λ antisymmetry | masked fraction |')
print('|---|---|---|---|---|')
for n in TWO3:
    i = R[n]['identities']
    print(f"| {n} | {f(i['I4']['max'])} | {f(i['I1']['max'])} | {f(i['Lambda_antisymmetry']['max'])} | {R[n]['diagnostics']['masked_fraction']:.2f} |")
print('\n### Rank-3 and scalar two-band forms (max over components)\n')
print('| Model | family | Q.4 T form | P1 (no mask) | P2 (no mask) | max \\|R/det[g] − 4\\|/4 | ∇Ω (relative) |')
print('|---|---|---|---|---|---|---|')
for n in TWO2+EMB:
    i = R[n]['identities']
    print(f"| {n} | {R[n]['family']} | {f(i['Q4c']['max'])} | {f(i['P1']['max'])} | {f(i['P2']['max'])} | "
          f"{f(i.get('R_over_det_minus_4', {}).get('max'))} | {f(i.get('nabla_Omega_relative', {}).get('max'))} |")
print('\n### Diagnostics per model\n')
print('| Model | family | min gap | C_xy (lattice) | Ω_xy changes sign | min\\|Ω_xy\\|/max\\|Ω_xy\\| | masked fraction | ρ median (min, max) | ‖E‖/‖T‖ | max \\|Tr[N ∂P]\\| |')
print('|---|---|---|---|---|---|---|---|---|---|')
for n, m in R.items():
    d = m['diagnostics']
    rho = d.get('rho')
    rho_s = '—' if not rho else f"{rho['median']:.3f} ({rho['min']:.3f}, {rho['max']:.3f})"
    print(f"| {n} | {m['family']} | {d['min_gap']:.3f} | {round(d['C_xy_lattice'])} | {d['xy_sign_change']} | {d['xy_min_abs_over_max_abs']:.1e} | "
          f"{d['masked_fraction']:.3f} | {rho_s} | {f(d.get('normal_part_of_T'))} | {f(d.get('eq9_max_abs_Tr_N_dP'))} |")
print('\n### Eq. (11): term groups of L11 − (Eq. (11) as printed), relative to ‖Λ̃‖ (masked)\n')
print('| Model | Eq. (11) residual | G1 | G2 | G3 | G4 | G5 | G6 = C̃ | ‖Λ̃ − Eq. (11) − Σ G‖ |')
print('|---|---|---|---|---|---|---|---|---|')
for n, m in R.items():
    d = m.get('M11_difference')
    if d:
        g = d['relative_norms']
        print(f"| {n} | {d['M11_residual_overall']:.2f} | "+' | '.join(f"{g[k]:.2f}" for k in ('G1', 'G2', 'G3', 'G4', 'G5', 'G6'))+f" | {d['groups_close_M11']:.1e} |")
