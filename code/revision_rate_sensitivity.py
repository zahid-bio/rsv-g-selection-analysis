"""Audit occupancy and scale sensitivity without choosing favorable filters.
All comparisons are exploratory. Normalized contrast excludes alpha=beta=0
(undefined relative rates). Spatial shifts move rates, occupancy, and informativeness together; region
masks remain fixed. Group sizes can vary across relocations.
"""
import csv,json
from pathlib import Path
import numpy as np
from Bio import SeqIO
from scipy import stats
from map_numbering_rsv import build_aln_to_a2
from revision_robustness import rbc_matrix,write_csv
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/revision'
def main():
 rows=[];codons=[]
 for ds in ['rsv_a','rsv_b']:
  mapping,_=build_aln_to_a2(ROOT/f'results/{ds}_prot_aligned_with_A2.fasta','M11486_A2')
  aln=np.array([list(str(r.seq)) for r in SeqIO.parse(ROOT/f'results/{ds}_codon_aligned.fasta','fasta')]).reshape(-1,len(mapping),3)
  occupancy=np.isin(aln,list('ACGT')).all(axis=2).mean(axis=0)
  raw=np.array(json.loads((ROOT/f'results/{ds}_fel.json').read_text())['MLE']['content']['0'])
  alpha,beta=raw[:,0],raw[:,1];difference=beta-alpha
  ccr=np.array([v is not None and 157<=v<=198 for v in mapping.values()]);mucin=np.array([v is not None and 199<=v<=298 for v in mapping.values()])
  for i,a2 in mapping.items():
   codons.append(dict(dataset=ds,aln_codon=i,a2_residue=a2 or '',occupancy=float(occupancy[i-1]),alpha=float(alpha[i-1]),beta=float(beta[i-1]),alpha_plus_beta_zero=bool(alpha[i-1]+beta[i-1]==0)))
  metrics={'beta_minus_alpha':difference,'beta_minus_alpha_informative':difference,'relative_beta_minus_alpha':np.divide(difference,beta+alpha,out=np.zeros_like(difference),where=beta+alpha>0)}
  for metric,values in metrics.items():
   for threshold in [0,.90,.95,1.0]:
    usable=occupancy>=threshold
    if metric!='beta_minus_alpha':usable&=(alpha+beta>0)
    a=ccr&usable;b=mucin&usable;observed=rbc_matrix(values[None,:],a,b)[0]
    # Relocate the rate and its occupancy/informativeness together.
    # Leaving an outcome-dependent eligibility mask fixed is invalid.
    null=[]
    for k in range(len(values)):
     relocated=np.roll(values,k);valid=np.roll(usable,k)
     assert np.any(ccr&valid) and np.any(mucin&valid), 'Empty shifted group'
     null.append(rbc_matrix(relocated[None,:],ccr&valid,mucin&valid)[0])
    null=np.asarray(null)
    u,p=stats.mannwhitneyu(values[a],values[b],alternative='less')
    rows.append(dict(dataset=ds,metric=metric,minimum_occupancy=threshold,n_ccr=int(a.sum()),n_mucin=int(b.sum()),rank_biserial=float(observed),conventional_mwu_p=float(p),circular_shift_p=float(np.mean(null<=observed+1e-12)),scope='exploratory; filtered statistic; conditional on fit'))
 write_csv('rate_occupancy_audit.csv',codons);write_csv('rate_occupancy_sensitivity.csv',rows)
 for r in rows:print(r)
if __name__=='__main__':main()
