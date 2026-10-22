"""Phase 2a, Task D3: figures (PNG and PDF) in figures/.

python phase2a_figures.py   (from this folder)

Figure 1 (library_size_condition): kept library size and full-OLS condition number (scaled training
design, main library) against the order of q, per component; source results/fit_n<n>.json.
Re F_xy and Im F_xy share a library (same size); Im F_xy is drawn dashed with open squares.
Figure 2 (lasso_path_<target>): support size along the LASSO path for the D1 (eps^C) and D2 (eps^V)
runs, both paths; KKT failures marked with a cross; reference support sizes as horizontal lines;
source results/lasso_retry/<target>_<basis>_<path>.json.
"""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from common import HERE  # noqa: E402

FIG = HERE/'figures'
COMPONENTS = (('xx', 'Re F_xx'), ('xy', 'Re F_xy'), ('yy', 'Re F_yy'), ('xy_im', 'Im F_xy'))
COLORS = dict(xx='#1b6ca8', xy='#d1495b', yy='#2e933c', xy_im='#8f5aa8')


def figure_library():
    sizes, conds = {c: [] for c, _ in COMPONENTS}, {c: [] for c, _ in COMPONENTS}
    for n in range(5):
        r = json.loads((HERE/'results'/f'fit_n{n}.json').read_text())
        for c, _ in COMPONENTS:
            entry = r['fits'].get(f'n{n}_{c}|main')
            sizes[c].append((n, entry['columns']) if entry else None)
            conds[c].append((n, entry['full_ols']['condition_number']) if entry else None)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    for c, label in COMPONENTS:
        style = 's--' if c == 'xy_im' else 'o-'
        pts = [p for p in sizes[c] if p]
        axes[0].plot([p[0] for p in pts], [p[1] for p in pts], style, color=COLORS[c], label=label, mfc='none' if c == 'xy_im' else None)
        pts = [p for p in conds[c] if p]
        axes[1].semilogy([p[0] for p in pts], [p[1] for p in pts], style, color=COLORS[c], label=label, mfc='none' if c == 'xy_im' else None)
    axes[0].set(xlabel='order of q', ylabel='library columns (kept)', title='Library size', xticks=range(5))
    axes[1].set(xlabel='order of q', ylabel='full-OLS condition number', title='Conditioning', xticks=range(5))
    axes[0].legend(frameon=False, fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(FIG/f'library_size_condition.{ext}', dpi=200)


def figure_path(target, title):
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    styles = dict(epsC=('#1b6ca8', '(eps^C, Delta) basis'), epsV=('#d1495b', '(eps^V, Delta) basis'))
    for basis, (color, label) in styles.items():
        ref = None
        for path, ls in (('p61', '-'), ('t005', '--')):
            f = HERE/'results'/'lasso_retry'/f'{target}_{basis}_{path}.json'
            if not f.exists():
                continue
            r = json.loads(f.read_text())
            ref = r['reference_size']
            pts = r['points']
            x = [p['lambda_over_max'] for p in pts]
            ax.semilogx(x, [p['size'] for p in pts], ls, color=color, marker='.', label=f'{label}, {path}')
            bad = [p for p in pts if not p['converged']]
            ax.semilogx([p['lambda_over_max'] for p in bad], [p['size'] for p in bad], 'x', color='k', ms=9, mew=2)
        if ref is not None:
            ax.axhline(ref, color=color, lw=1, alpha=0.6, ls=':')
    ax.plot([], [], 'x', color='k', label='KKT failure (path stops)')
    ax.plot([], [], ':', color='gray', label='reference support size')
    ax.invert_xaxis()
    ax.set(xlabel='lambda / lambda_max', ylabel='support size', title=title)
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(FIG/f'lasso_path_{target}.{ext}', dpi=200)


if __name__ == '__main__':
    FIG.mkdir(exist_ok=True)
    figure_library()
    figure_path('n3_xy_im', 'q^3 coefficient of Im[F^VV_xy]: LASSO support along the path')
    figure_path('n4_xx', 'q^4 coefficient of Re[F^VV_xx]: LASSO support along the path')
    print('figures written to', FIG)
