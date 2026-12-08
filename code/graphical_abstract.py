"""Data-driven summary; screening sites and regional evidence remain exploratory."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
ROOT=Path(__file__).resolve().parents[1]
rows=list(csv.DictReader((ROOT/"results/meme/summary_fel_meme_sites.csv").open()))
fig,ax=plt.subplots(figsize=(10,4.8));ax.set_xlim(0,310);ax.set_ylim(0,10);ax.axis("off")
ax.text(155,9.3,"RSV G selection patterns are consistent with conserved-core constraint",
        ha="center",fontsize=12,fontweight="bold")
for start,end,color,label in [(1,156,"#bbbbbb","N-terminal region"),(157,198,"#5c8abd","CCR"),(199,298,"#d5a276","C-terminal mucin")]:
 ax.add_patch(Rectangle((start,5.4),end-start+1,1,facecolor=color,edgecolor="black"))
 ax.text((start+end)/2,5.9,label,ha="center",va="center",fontsize=9)
ax.add_patch(Rectangle((182,5.4),5,1,fill=False,edgecolor="#b8860b",lw=2))
ax.annotate("CX3C 182-186",xy=(184,6.4),xytext=(225,7.5),ha="center",fontsize=9,
            arrowprops=dict(arrowstyle="->"))
for ds,y,marker,label in [("rsv_a",4.6,"o","RSV-A"),("rsv_b",3.7,"s","RSV-B")]:
 subset=[r for r in rows if r['dataset']==ds and r['reference_residue']]
 for r in subset:
  x=int(r['reference_residue']);ax.plot(x,y,marker=marker,color="#222222",ms=5)
 ax.text(4,y,label,va="center",fontsize=9)
for x in [1,157,199,298]:ax.text(x,5.05,str(x),ha="center",fontsize=8)
ax.text(155,2.7,"Markers: union of mapped FEL/MEME screening sites; no RSV site survives BH-FDR.",ha="center",fontsize=9)
ax.text(155,1.7,"RSV-A CCR vs mucin: small-to-moderate shift (rank-biserial -0.264).\n"
        "Block-permutation p = 0.012-0.016; circular-shift p = 0.059. RSV-B: non-significant.",
        ha="center",va="center",fontsize=9,linespacing=1.6)
ax.text(155,0.45,"No enrichment evidence for CCR/CX3C; sparse MEME signals occur in broader CCR and N-terminal regions.\n"
        "Spatial checks are conditional on fitted rates and do not propagate phylogenetic uncertainty.",
        ha="center",fontsize=8,color="0.3",linespacing=1.5)
fig.tight_layout();fig.savefig(ROOT/"figures/graphical_abstract.png",dpi=300,bbox_inches="tight");plt.close(fig)
