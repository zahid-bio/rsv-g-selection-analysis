"""Sequence-to-FEL power calibration conditional on the observed phylogeny.
AliSim MG codons, empirical F1X4 frequencies, G4 shape .5, archived observed
topologies/branch lengths and observed codon-availability masks. Every replicate gets
fresh global/site FEL estimates. Does not simulate phylogeny inference,
sampling/annotation errors, episodic selection, or uncertainty of the generator.
All scenarios and seeds fixed in config before fits; failed fits abort analysis.
"""
import argparse,concurrent.futures,csv,json,os,subprocess,time
from pathlib import Path
import numpy as np
from scipy import stats
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from map_numbering_rsv import build_aln_to_a2
from apply_fdr import benjamini_hochberg
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/revision/power_simulation'
SCENARIOS={'null':(0,None),'CCR3':(3,'CCR'),'CCR12':(12,'CCR'),'CX3C3':(3,'CX3C')}

def mask_codon(simulated, observed):
    if len(simulated)!=3 or len(observed)!=3:
        raise ValueError("Codon mask requires triplets")
    return simulated if set(observed) <= set('ACGT') else '---'


def run(command,log,env=None):
 with Path(log).open('w') as handle:
  subprocess.run(command,cwd=ROOT,env=env,stdout=handle,stderr=subprocess.STDOUT,check=True)

def one(job,iqtree,hyphy,libpath):
 ds,scenario,rep=job;index=['null','CCR3','CCR12','CX3C3'].index(scenario)
 seed=711000+(['rsv_a','rsv_b'].index(ds))*100000+index*10000+rep*10
 folder=OUT/ds/scenario/f'{rep:03d}';folder.mkdir(parents=True,exist_ok=True)
 result=folder/'result.json'
 if result.exists():return json.loads(result.read_text())
 mapping,_=build_aln_to_a2(ROOT/f'results/{ds}_prot_aligned_with_A2.fasta','M11486_A2')
 observed={r.id:str(r.seq) for r in SeqIO.parse(ROOT/f'results/{ds}_codon_aligned.fasta','fasta')}
 L=len(mapping);domain={i for i,a2 in mapping.items() if a2 is not None}
 ccr={i for i,a2 in mapping.items() if a2 is not None and 157<=a2<=198}
 motif={i for i,a2 in mapping.items() if a2 is not None and 182<=a2<=186}
 counts={n:sum(seq.count(n) for seq in observed.values()) for n in 'ACGT'};total=sum(counts.values())
 freq='/'.join(f'{counts[n]/total:.12f}' for n in 'ACGT')
 rng=np.random.default_rng(seed);n,region=SCENARIOS[scenario]
 truth=set(map(int,rng.choice(sorted(ccr if region=='CCR' else motif),n,replace=False))) if n else set()
 (folder/'truth.json').write_text(json.dumps({'seed':seed,'true_positive_alignment_codons':sorted(truth)},indent=2)+'\n')
 streams={}
 for kind,omega in [('background',.5)]+([('positive',5)] if n else []):
  prefix=folder/kind;model=f'MG{{{omega}}}+F1X4{{{freq}}}+G4{{0.5}}'
  run([iqtree,'--alisim',str(prefix),'-m',model,'-t',str(ROOT/f'results/{ds}_codon_iqtree.treefile'),
       '--length',str(3*L),'--out-format','fasta','-seed',str(seed+(kind=='positive')),'-T','1','--branch-scale','3','--prefix',str(prefix)],folder/f'{kind}.log')
  streams[kind]={r.id:str(r.seq) for r in SeqIO.parse(prefix.with_suffix('.fa'),'fasta')}
  assert set(streams[kind])==set(observed)
  assert all(len(s)==3*L for s in streams[kind].values())
 records=[]
 for name,mask in observed.items():
  codons=[]
  for col in range(1,L+1):
   sl=slice((col-1)*3,col*3)
   simulated=streams['positive' if col in truth else 'background'][name][sl]
   # A codon with any ambiguity is wholly unobserved in this calibration.
   # Combining new bases with an old IUPAC symbol can create artificial stops.
   codons.append(mask_codon(simulated,mask[sl]))
  records.append(SeqRecord(Seq(''.join(codons)),id=name,description=''))
 assert all('*' not in str(r.seq.translate(gap='-')) for r in records), 'Stop codon in simulation'
 aln=folder/'simulated.fasta';SeqIO.write(records,aln,'fasta');fel=folder/'fel.json'
 command=[hyphy]
 if libpath:command += ['LIBPATH='+libpath]
 command += ['fel','--alignment',str(aln),'--tree',str(ROOT/f'results/{ds}_codon_iqtree.treefile'),
             '--branches','All','--srv','Yes','--pvalue','.05','--resample','0','--ci','No','--output',str(fel)]
 started=time.monotonic();run(command,folder/'fel.log',{**os.environ,'OMP_NUM_THREADS':'1'})
 raw=json.loads(fel.read_text())['MLE']['content']['0'];assert len(raw)==L
 positive={i for i,r in enumerate(raw,1) if r[1]>r[0] and r[4]<=.05}
 q=benjamini_hochberg([r[4] for r in raw]);bh={i for i in positive if q[i-1]<=.05}
 mapped=positive&domain;n_detected=len(mapped)
 row=dict(dataset=ds,scenario=scenario,replicate=rep,seed=seed,n_taxa=len(observed),alignment_codons=L,
          eligible_reference_codons=len(domain),n_true_selected=n,n_detected=len(positive),n_detected_mapped=n_detected,
          true_positive_hits=len(positive&truth),false_positive_hits=len(positive-truth),n_fdr_positive=len(bh),
          fel_seconds=time.monotonic()-started)
 for target,region_set in [('CCR',ccr),('CX3C',motif)]:
  hits=len(mapped&region_set)
  p=float(stats.hypergeom.sf(hits-1,len(domain),len(region_set&domain),n_detected)) if n_detected else 1.
  row[f'{target}_enrichment_p']=p;row[f'{target}_enrichment_reject']=p<=.05
 result.write_text(json.dumps(row,indent=2)+'\n');return row

def summarize():
 rows=[json.loads(p.read_text()) for p in sorted(OUT.glob('*/*/*/result.json'))]
 if not rows:return
 with (OUT/'replicates.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 summaries=[]
 for ds in ['rsv_a','rsv_b']:
  for scenario in SCENARIOS:
   sub=[r for r in rows if r['dataset']==ds and r['scenario']==scenario];N=len(sub)
   if not N:continue
   for target in ['CCR','CX3C']:
    count=sum(r[f'{target}_enrichment_reject'] for r in sub)
    ci=stats.binomtest(count,N).proportion_ci(confidence_level=.95,method='exact')
    ntrue=sum(r['n_true_selected'] for r in sub);tp=sum(r['true_positive_hits'] for r in sub)
    summaries.append(dict(dataset=ds,scenario=scenario,target_region=target,completed=N,rejections=count,
                          rejection_probability=count/N,ci95_low=float(ci.low),ci95_high=float(ci.high),
                          mean_detected_mapped=float(np.mean([r['n_detected_mapped'] for r in sub])),
                          per_true_site_detection=tp/ntrue if ntrue else '',
                          scope='model-based; conditional on archived topology/depth/gap mask; global FEL fit repeated'))
 with (OUT/'summary.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(summaries[0]),lineterminator='\n');w.writeheader();w.writerows(summaries)
 print('Completed',len(rows),'replicates',flush=True)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--iqtree');ap.add_argument('--hyphy');ap.add_argument('--libpath');ap.add_argument('--replicates',type=int,default=20);ap.add_argument('--workers',type=int,default=6);ap.add_argument('--summarize-only',action='store_true');args=ap.parse_args()
 OUT.mkdir(parents=True,exist_ok=True)
 if args.summarize_only:summarize();return
 config={'replicates_per_dataset_scenario':args.replicates,'scenarios':SCENARIOS,'seed_formula':'711000 + dataset_index*100000 + scenario_index*10000 + replicate*10',
         'background_omega':.5,'selected_omega':5,'rate_heterogeneity':'G4 shape 0.5','frequencies':'empirical F1X4 A/C/G/T','gap_mask':'whole codon missing if any original base is not A/C/G/T',
         'generator_tree':'original archived IQ-TREE topology; nucleotide branch lengths multiplied by 3 for codon-state simulation','enrichment_rule':'exact hypergeometric one-sided p <= .05; simulation calibrates finite-site sequence-to-FEL pipeline, not sampling/tree inference'}
 config=json.loads(json.dumps(config))
 p=OUT/'config.json'
 if p.exists() and json.loads(p.read_text())!=config:raise ValueError('Existing simulation config differs; preserve it and choose a new output directory')
 p.write_text(json.dumps(config,indent=2)+'\n')
 jobs=[(ds,s,r) for ds in ['rsv_a','rsv_b'] for s in SCENARIOS for r in range(args.replicates)]
 with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
  futures={pool.submit(one,j,args.iqtree,args.hyphy,args.libpath):j for j in jobs}
  for i,f in enumerate(concurrent.futures.as_completed(futures),1):
   try:row=f.result()
   except Exception as exc:
    print('FAILED',futures[f],repr(exc),flush=True)
    for pending in futures:pending.cancel()
    raise
   print(i,'/',len(jobs),row['dataset'],row['scenario'],row['replicate'],round(row['fel_seconds'],1),'s',flush=True)
   if i%10==0:summarize()
 summarize()
if __name__=='__main__':main()
