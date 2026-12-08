"""Revision sensitivity and conditional-power plots from archived audit tables."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
rows=list(csv.DictReader((ROOT/'results/revision/spatial_robustness.csv').open()))
fig,axes=plt.subplots(1,2,figsize=(10,4))
for ax,ds,title in zip(axes,['rsv_a','rsv_b'],['RSV-A','RSV-B']):
 subset=[r for r in rows if r['dataset']==ds]
 labels=['Circular\nshift','Blocks\n5 codons','Blocks\n10 codons','Blocks\n20 codons']
 ax.bar(labels,[float(r['p_one_sided']) for r in subset],color='#537fa8')
 ax.axhline(.05,ls='--',color='black',lw=1)
 for i,r in enumerate(subset):ax.text(i,float(r['p_one_sided'])+.003,f"{float(r['p_one_sided']):.3f}",ha='center',fontsize=9)
 ax.set_ylim(0,.13);ax.set_ylabel('One-sided conditional permutation p');ax.set_title(title)
fig.suptitle('Sensitivity to spatial randomization scheme (exploratory)');fig.tight_layout()
fig.savefig(ROOT/'figures/revision_spatial_robustness.png',dpi=300);plt.close(fig)
rows=list(csv.DictReader((ROOT/'results/revision/conditional_enrichment_power.csv').open()))
fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True)
for ax,reg in zip(axes,['CCR','CX3C']):
 for ds,label in [('rsv_a','RSV-A, n=3 / 298 eligible'),('rsv_b','RSV-B, n=3 / 294 eligible'),('pooled_descriptive','Pooled descriptive, n=6 / 298')]:
  sub=[r for r in rows if r['dataset']==ds and r['region']==reg]
  ax.plot([float(r['relative_sampling_odds']) for r in sub],[float(r['conditional_power']) for r in sub],marker='o',label=label)
 ax.set_xscale('log');ax.set_ylim(0,1);ax.set_title(reg);ax.set_xlabel('Relative sampling odds inside region');ax.grid(alpha=.2)
axes[0].set_ylabel('Exact conditional rejection probability');axes[1].legend(fontsize=7)
fig.suptitle('Site-count power conditional on detected-site count; excludes tree/FEL detection power',fontsize=10)
fig.tight_layout();fig.savefig(ROOT/'figures/revision_conditional_power.png',dpi=300);plt.close(fig)
