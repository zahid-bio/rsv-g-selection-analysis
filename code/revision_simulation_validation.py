"""Validate declared codon-unit conversion, masks and simulation outputs."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/revision/power_simulation'
def pdistance(path):
 a=np.array([list(str(r.seq)) for r in SeqIO.parse(path,'fasta')]);v=np.isin(a,list('ACGT')).astype(np.int16)
 total=v@v.T;matches=sum((a==x).astype(np.int16)@(a==x).astype(np.int16).T for x in 'ACGT');i,j=np.triu_indices(len(a),1)
 return float(np.mean((total[i,j]-matches[i,j])/total[i,j]))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--allow-partial',action='store_true',help='Explicitly validate an interim run without asserting completeness');args=ap.parse_args()
 config=json.loads((OUT/'config.json').read_text())
 rows=[];count=0
 for ds in ['rsv_a','rsv_b']:
  observed={r.id:str(r.seq) for r in SeqIO.parse(ROOT/f'results/{ds}_codon_aligned.fasta','fasta')}
  for folder in sorted((OUT/ds).glob('*/*')):
   if not (folder/'result.json').exists():continue
   records={r.id:str(r.seq) for r in SeqIO.parse(folder/'simulated.fasta','fasta')};assert set(records)==set(observed)
   for name,seq in records.items():
    assert len(seq)==len(observed[name])
    for col in range(0,len(seq),3):
     if set(observed[name][col:col+3])<=set('ACGT'):assert set(seq[col:col+3])<=set('ACGT')
     else:assert seq[col:col+3]=='---'
   assert all('*' not in str(r.seq.translate(gap='-')) for r in SeqIO.parse(folder/'simulated.fasta','fasta'))
   raw=json.loads((folder/'fel.json').read_text())['MLE']['content']['0']
   assert len(raw)==len(next(iter(observed.values())))//3
   assert all(np.isfinite(r).all() and 0<=r[4]<=1 for r in np.asarray(raw))
   assert '--branch-scale 3' in (folder/'background.log').read_text()
   rows.append(dict(dataset=ds,scenario=folder.parent.name,replicate=int(folder.name),mean_pairwise_nt_difference=pdistance(folder/'simulated.fasta')));count+=1
 if not args.allow_partial:
  for ds in ['rsv_a','rsv_b']:
   for scenario in config['scenarios']:
    replicates=[r['replicate'] for r in rows if r['dataset']==ds and r['scenario']==scenario]
    assert sorted(replicates)==list(range(config['replicates_per_dataset_scenario'])), (ds,scenario,'Missing or duplicate replicates')
  assert count==2*len(config['scenarios'])*config['replicates_per_dataset_scenario']
 if rows:
  with (OUT/'divergence_validation.csv').open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 summary={ds:{'observed_mean_pairwise_nt_difference':pdistance(ROOT/f'results/{ds}_codon_aligned.fasta'),
              'null_simulation_mean':float(np.mean([r['mean_pairwise_nt_difference'] for r in rows if r['dataset']==ds and r['scenario']=='null'])) if any(r['dataset']==ds and r['scenario']=='null' for r in rows) else None} for ds in ['rsv_a','rsv_b']}
 (OUT/'validation_summary.json').write_text(json.dumps({'validated_completed_fits':count,'all_declared_fits_required':not args.allow_partial,'divergence':summary,'branch_scale':3,'why':'nucleotide per-site tree lengths expressed as codon-state lengths; see development unit check'},indent=2)+'\n')
 print('Validated',count,'completed sequence/FEL fits; masks, no stops, finite rates and p-values')
if __name__=='__main__':main()
