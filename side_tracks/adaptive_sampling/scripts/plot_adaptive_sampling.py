"""Plot saved, frozen online-audit results; no fits or labels generated."""
import os,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];OUT=Path(os.environ['QGEOM_OUTPUT_DIR']);OUT.mkdir(parents=True,exist_ok=True)
data=json.loads((ROOT/'workflow/work/ADAPTIVE_KUBO_ONLINE/audit-01/results.json').read_text())
names=['Random','Geometry only','Adaptive','Full-feature\nD-optimal'];methods=['random','geometry','adaptive','full_feature_dopt'];colors=['#9299a8','#dd9d41','#277da8','#4b9b72']
fig,axes=plt.subplots(1,2,figsize=(10,4.6),sharey=True)
for ax,regime,title in zip(axes,['broad','redundant'],['Broadly varied spectra','90% repeated-gap pool (stress test)']):
    rows=[next(r for r in data['summary'] if r['regime']==regime and r['strategy']==m) for m in methods]
    ax.bar(np.arange(4),[r['total_labels_spent'] for r in rows],color=colors,width=.65)
    for i,r in enumerate(rows):ax.text(i,r['total_labels_spent']+3,f"{r['total_labels_spent']} labels\n{r['successes']}/12 recovered",ha='center',va='bottom',fontsize=9)
    ax.set_xticks(np.arange(4),names,fontsize=9);ax.set_title(title,fontsize=11);ax.set_ylim(0,155);ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Total scalar Kubo labels used in 12 paired trials')
fig.suptitle('Spectral diversity saves labels; adaptive selection ties the label-blind control',fontsize=12)
fig.text(.5,.015,'Same 4-label initialization; common online stopping rule; 24-label cap per trial. Failures include spent labels.\nFixed 25-model Q1 benchmark; geometric preprocessing and held-out validation costs excluded from bars.',ha='center',fontsize=8)
fig.tight_layout(rect=[0,.09,1,.93]);fig.savefig(OUT/'comparison.png',dpi=180);fig.savefig(OUT/'comparison.pdf');plt.close(fig)
print(str(OUT/'comparison.png'))
