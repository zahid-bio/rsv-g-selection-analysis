"""Generate revision LaTeX tables directly from audit outputs."""
import csv,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'papers/revision'
def load(name):
 with (ROOT/'results/revision'/name).open() as handle:return list(csv.DictReader(handle))
def ranges(nums):
 nums=sorted(nums);groups=[]
 for x in nums:
  if groups and x==groups[-1][-1]+1:groups[-1].append(x)
  else:groups.append([x])
 return ', '.join(str(g[0]) if len(g)==1 else f'{g[0]}--{g[-1]}' for g in groups)
def table(caption,label,columns,header,rows):
 return '\n'.join([r'\begin{table}[H]',r'\centering',r'\small',r'\ifdefined\MARKED\color{blue}\fi',r'\setlength{\tabcolsep}{5pt}',
                  '\\caption{'+r'\ifdefined\MARKED\color{blue}\fi '+caption+'}',r'\label{'+label+'}',r'\begin{tabular}{'+columns+'}',r'\toprule',header+r' \\',r'\midrule',
                  *[' & '.join(map(str,row))+r' \\' for row in rows],r'\bottomrule',r'\end{tabular}',r'\end{table}',''])
def main():
 OUT.mkdir(exist_ok=True,parents=True);rows=[]
 for ds,name in [('rsv_a','RSV-A'),('rsv_b','RSV-B')]:
  d=json.loads((ROOT/f'results/{ds}_region_selection.json').read_text())['tests'];kw=d['kruskal_Nterm_CCR_Mucin']
  rows.append([name,'N-term/CCR/mucin','KW',f"$H={kw['H']:.2f}$",f"$\\epsilon^2={kw['epsilon_squared']:.3f}$",f"{kw['p']:.4f}"])
  for key,comparison in [('CCR_vs_Mucin_dNdS_less',r'CCR $<$ mucin'),('CCR_vs_nonCCR_dNdS_less',r'CCR $<$ rest')]:
   t=d[key];rows.append([name,comparison,'MWU',f"$U={t['U']:.1f}$",f"$r_{{bc}}={t['rank_biserial']:.3f}$",f"{t['p_one_sided_CCR_lower']:.4f}"])
  t=d['fisher_purifying_CCR_gt_Mucin'];rows.append([name,'Purifying: CCR/mucin','Fisher',f"OR={t['odds_ratio']:.3f}",'--',f"{t['p_one_sided_CCR_more_purifying']:.4f}"])
 (OUT/'region_table.tex').write_text(table(r'Exploratory regional comparisons. Conventional KW, MWU, and Fisher $p$-values are unadjusted and do not account for codon dependence. Fisher uses 5/42 versus 7/100 purifying codons in RSV-A and 5/42 versus 10/96 in RSV-B. See spatial sensitivity results in Supplementary Table~\ref{tab:spatial}.','tab:region_selection','lllrrr',r'Target & Comparison & Test & Statistic & Effect & $p$',rows))
 rows=[]
 for ds,name in [('rsv_a','RSV-A'),('rsv_b','RSV-B')]:
  sub=[r for r in load('spatial_robustness.csv') if r['dataset']==ds]
  for r in sub:
   scheme='Circular shift' if r['method']=='circular_shift' else f"Blocks: {r['block_codons']} codons"
   rows.append([name,scheme,r['replicates'],f"{float(r['rank_biserial']):.3f}",f"{float(r['p_one_sided']):.4f}"])
 text=table('Spatial sensitivity of the CCR-versus-mucin contrast. Circular shifts enumerate all offsets including identity; block permutations use random origins. These conditional comparisons do not propagate tree or site-estimation uncertainty.','tab:spatial','llrrr',r'Target & Scheme & Replicates & $r_{bc}$ & One-sided $p$',rows)
 d=json.loads((ROOT/'results/revision/rsv_a_exclude_pair_region_selection.json').read_text());cm=d['tests']['CCR_vs_Mucin_dNdS_less']
 orig=json.loads((ROOT/'results/rsv_a_region_selection.json').read_text())['tests']['CCR_vs_Mucin_dNdS_less']
 rows=[['Taxa','108','106'],[r'CCR/mucin codons','42/100','42/100'],[r'CCR-minus-mucin $r_{bc}$',f"{orig['rank_biserial']:.3f}",f"{cm['rank_biserial']:.3f}"],['Conventional MWU $p$',f"{orig['p_one_sided_CCR_lower']:.5f}",f"{cm['p_one_sided_CCR_lower']:.5f}"]]
 old=[r for r in load('spatial_robustness.csv') if r['dataset']=='rsv_a'];new=load('exclude_pair_spatial_robustness.csv')
 for a,b in zip(old,new):
  scheme='Circular-shift $p$' if a['method']=='circular_shift' else f"Block {a['block_codons']}-codon $p$"
  rows.append([scheme,f"{float(a['p_one_sided']):.4f}",f"{float(b['p_one_sided']):.4f}"])
 newer=json.loads((ROOT/'results/revision/rsv_a_exclude_pair_reinferred_region_selection.json').read_text())['tests']['CCR_vs_Mucin_dNdS_less']
 new_spatial=load('exclude_pair_reinferred_spatial_robustness.csv')
 extras=['106','42/100',f"{newer['rank_biserial']:.3f}",f"{newer['p_one_sided_CCR_lower']:.5f}"]+[f"{float(r['p_one_sided']):.4f}" for r in new_spatial]
 for row,value in zip(rows,extras):row.append(value)
 text+=table('RSV-A pair-exclusion sensitivities (KC297324.1 and KU955276.1). Alignment columns are retained. FEL is refitted on either the pruned original topology or an independently re-inferred IQ-TREE/ModelFinder topology; TN+F+I+R2 is selected again.','tab:outlier','lrrr','Quantity & Original & Pruned & Re-inferred',rows)
 eligibility=load('codon_eligibility.csv');rows=[]
 for ds,name in [('rsv_a','RSV-A'),('rsv_b','RSV-B')]:
  sub=[r for r in eligibility if r['dataset']==ds];unmapped=[int(r['aln_codon_pos']) for r in sub if not r['a2_residue']]
  rows.append([name,len(sub),sum(bool(r['a2_residue']) for r in sub),len(unmapped),ranges(unmapped)])
 text+=table(r'Coordinate eligibility. Listed ranges are unmappable alignment codons, not missing A2 reference positions. RSV-B A2 residues 285--288 have no alignment column; all CCR/CX3C residues are retained. Complete per-column eligibility is deposited in \texttt{results/revision/codon\_eligibility.csv}.','tab:eligibility','lrrrp{5.2cm}',r'Target & Aligned & Mapped & Unmapped & Unmapped alignment codons',rows)
 grid=load('rate_occupancy_sensitivity.csv');rows=[]
 for metric,label in [('beta_minus_alpha','Raw/all'),('beta_minus_alpha_informative','Raw/nonzero'),('relative_beta_minus_alpha','Relative/nonzero')]:
  for threshold in [0,.9,.95,1]:
   row=[label,f'{threshold*100:.0f}\\%']
   for ds in ['rsv_a','rsv_b']:
    r=next(r for r in grid if r['dataset']==ds and r['metric']==metric and float(r['minimum_occupancy'])==threshold)
    row += [f"{r['n_ccr']}/{r['n_mucin']}",f"{float(r['rank_biserial']):.3f}",f"{float(r['circular_shift_p']):.4f}"]
   rows.append(row)
 text+=table(r'Complete exploratory coverage/rate-scale sensitivity grid. Raw denotes $\beta-\alpha$; nonzero excludes jointly zero rate estimates; relative denotes $(\beta-\alpha)/(\beta+\alpha)$. Coverage is the minimum fraction of unambiguous codons. Each subtype reports CCR/mucin codon counts, rank-biserial contrast and all-offset circular-shift $p$. Rates and eligibility move together. All comparisons are post hoc and unadjusted.','tab:coverage','llrrrrrr',r'Metric & Coverage & \multicolumn{3}{c}{RSV-A: $n$, $r_{bc}$, $p$} & \multicolumn{3}{c}{RSV-B: $n$, $r_{bc}$, $p$}',rows)
 power_path=ROOT/'results/revision/power_simulation/summary.csv'
 if power_path.exists():
  powers=load('power_simulation/summary.csv')
  # Never label an incomplete computation as a completed calibration.
  if len(powers)==16 and all(int(r['completed'])==20 for r in powers):
   labels={'null':'None','CCR3':'3 CCR','CCR12':'12 CCR','CX3C3':'3 CX3C'};rows=[]
   for r in powers:
    ci=f"{100*float(r['rejection_probability']):.0f} [{100*float(r['ci95_low']):.1f}, {100*float(r['ci95_high']):.1f}]"
    rows.append([r['dataset'].replace('rsv_a','RSV-A').replace('rsv_b','RSV-B'),labels[r['scenario']],r['target_region'],f"{r['rejections']}/{r['completed']}",ci,f"{float(r['mean_detected_mapped']):.2f}"])
   block=table(r'Sequence-to-FEL calibration on the observed phylogenies. All 160 fits are included (20 per subtype/scenario). Positive sites use $\omega=5$ against background $\omega=0.5$. Rejection uses the exact hypergeometric analogue of the original enrichment test at 0.05 per target without multiplicity adjustment; intervals are exact 95\% binomial confidence intervals. The final column is the mean number of mapped screening-positive sites. Both targets are reported in every scenario, including off-target comparisons. These are model-dependent estimates with limited Monte Carlo precision, not sampling/topology-averaged power.','tab:sequence_power','lllrlr',r'Target & True positives & Test region & Rejects & Rejection \% [95\% CI] & Mean detected',rows)
   block=block.replace(r'\begin{table}[H]',r'\begin{table}[p]').replace(r'\small',r'\begingroup\singlespacing\scriptsize',1).replace(r'\end{table}',r'\endgroup'+'\n'+r'\end{table}')
   text+=block
 (OUT/'supplement_tables.tex').write_text(text)
if __name__=='__main__':main()
