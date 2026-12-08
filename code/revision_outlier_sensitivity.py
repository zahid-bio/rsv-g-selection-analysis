"""Reproduce the pair-exclusion FEL fit and regional/spatial summaries.
Usage: python code/revision_outlier_sensitivity.py --hyphy /path/to/hyphy
For a source build add --libpath /path/to/hyphy/res. Uses pruned topology,
not a newly inferred topology. Requires the pinned HyPhy 2.5.100 version.
"""
import argparse,os,subprocess,json
from pathlib import Path
from Bio import SeqIO,Phylo
from region_selection_analysis import main as regional_main
from map_numbering_rsv import build_aln_to_a2
from revision_robustness import spatial,write_csv
ROOT=Path(__file__).resolve().parents[1]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--hyphy',required=True);ap.add_argument('--libpath');ap.add_argument('--threads',type=int,default=4);args=ap.parse_args()
 out=ROOT/'results/revision';out.mkdir(parents=True,exist_ok=True);excluded={'KC297324.1','KU955276.1'}
 recs=list(SeqIO.parse(ROOT/'results/rsv_a_codon_aligned.fasta','fasta'));assert excluded <= {r.id for r in recs}
 aln=out/'rsv_a_exclude_pair_codon.fasta';treefile=out/'rsv_a_exclude_pair_pruned.treefile';fel=out/'rsv_a_exclude_pair_fel.json'
 SeqIO.write([r for r in recs if r.id not in excluded],aln,'fasta')
 tree=Phylo.read(ROOT/'results/rsv_a_codon_iqtree.treefile','newick')
 for name in sorted(excluded):tree.prune(name)
 Phylo.write(tree,treefile,'newick',format_branch_length='%1.12f')
 command=[args.hyphy]
 if args.libpath:command+=[f'LIBPATH={args.libpath}']
 command+=['fel','--alignment',str(aln),'--tree',str(treefile),'--branches','All','--srv','Yes','--pvalue','0.05','--resample','0','--ci','No','--output',str(fel)]
 with (out/'rsv_a_exclude_pair_fel_console.log').open('w') as log:
  subprocess.run(command,cwd=ROOT,env={**os.environ,'OMP_NUM_THREADS':str(args.threads)},stdout=log,stderr=subprocess.STDOUT,check=True)
 os.chdir(ROOT)
 regional_main(['--fel-json',str(fel),'--aln-with-A2','results/rsv_a_prot_aligned_with_A2.fasta','--label','revision/rsv_a_exclude_pair'])
 m,_=build_aln_to_a2(ROOT/'results/rsv_a_prot_aligned_with_A2.fasta','M11486_A2')
 rows,_=spatial('rsv_a_exclude_pair',fel,m);write_csv('exclude_pair_spatial_robustness.csv',rows)
if __name__=='__main__':main()
