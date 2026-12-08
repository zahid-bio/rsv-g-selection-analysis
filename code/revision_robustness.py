"""Revision checks conditional on archived FEL fits; no phylogenetic bootstrap.

Spatial sensitivity uses rank-biserial CCR-minus-mucin contrasts after
circular shifts (all offsets, exact) and random-origin contiguous block
permutations (5, 10, 20 codons; 10,000 replicates; seed 20261107). These
preserve local runs, not uncertainty of the shared tree or rate estimation.
All choices are fixed here, and all block sizes are reported.
Power is exact conditional site-count power under a weighted sampling
alternative (Fisher noncentral hypergeometric), not end-to-end FEL power.
"""
import csv
import json
from pathlib import Path
import numpy as np
from scipy import stats
from Bio import SeqIO
from map_numbering_rsv import build_aln_to_a2

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/revision'
SEED = 20261107
N_PERM = 10000
BLOCKS = (5, 10, 20)


def write_csv(name, rows):
    with (OUT / name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def rbc_matrix(values, ccr, mucin):
    """Midrank U contrast, with ties, vectorized over permutations."""
    pooled = np.concatenate([values[:, ccr], values[:, mucin]], axis=1)
    ranks = stats.rankdata(pooled, axis=1)
    n, m = int(ccr.sum()), int(mucin.sum())
    u = ranks[:, :n].sum(axis=1) - n * (n + 1) / 2
    return 2 * u / (n * m) - 1


def spatial(label, fel_path, mapping):
    data = json.loads(Path(fel_path).read_text())['MLE']['content']['0']
    assert len(data) == len(mapping), 'FEL/alignment coordinate mismatch'
    values = np.array([r[1] - r[0] for r in data])
    ccr = np.array([mapping[i] is not None and 157 <= mapping[i] <= 198 for i in range(1,len(values)+1)])
    mucin = np.array([mapping[i] is not None and 199 <= mapping[i] <= 298 for i in range(1,len(values)+1)])
    observed = rbc_matrix(values[None,:], ccr, mucin)[0]
    shifts = np.array([np.roll(values,k) for k in range(len(values))])
    null = rbc_matrix(shifts,ccr,mucin)
    rows = [dict(dataset=label, method='circular_shift',block_codons='all',replicates=len(values),
                 rank_biserial=float(observed),p_one_sided=float(np.mean(null <= observed + 1e-12)),
                 seed='not random; all offsets including identity')]
    for size in BLOCKS:
        rng=np.random.default_rng(SEED + size)
        draws=[]
        for _ in range(N_PERM):
            rotated=np.roll(values,int(rng.integers(len(values))))
            chunks=[rotated[i:i+size] for i in range(0,len(values),size)]
            draws.append(np.concatenate([chunks[j] for j in rng.permutation(len(chunks))]))
        null=rbc_matrix(np.array(draws),ccr,mucin)
        rows.append(dict(dataset=label,method='random_origin_block_permutation',block_codons=size,
                         replicates=N_PERM,rank_biserial=float(observed),
                         p_one_sided=float((1+np.sum(null <= observed+1e-12))/(N_PERM+1)),seed=SEED+size))
    # Descriptive lag correlation on alignment order; not an effective-n estimator.
    acf=[]
    ranks=stats.rankdata(values)
    for lag in range(1,21):
        acf.append(dict(dataset=label,lag_codons=lag,spearman_lag=float(np.corrcoef(ranks[:-lag],ranks[lag:])[0,1])))
    return rows,acf


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    spatial_rows=[]; acf_rows=[]; eligibility=[]; absent=[]; fisher=[]; settings=[]
    for ds in ['rsv_a','rsv_b']:
        mapping,n=build_aln_to_a2(ROOT/f'results/{ds}_prot_aligned_with_A2.fasta','M11486_A2')
        rows,acf=spatial(ds,ROOT/f'results/{ds}_fel.json',mapping)
        spatial_rows+=rows;acf_rows+=acf
        for col,a2 in mapping.items():
            region=('insertion/unmappable' if a2 is None else 'Nterm' if a2<157 else 'CCR' if a2<=198 else 'Mucin')
            eligibility.append(dict(dataset=ds,aln_codon_pos=col,a2_residue=a2 if a2 else '',region=region,
                                    eligible_a2_test=a2 is not None,eligible_ccr_mucin_comparison=region in ['CCR','Mucin']))
        for a2 in sorted(set(range(1,299))-set(mapping.values())):
            absent.append(dict(dataset=ds,missing_a2_residue=a2,reason='reference residue deleted by MAFFT --add --keeplength; no alignment column'))
        region=json.loads((ROOT/f'results/{ds}_region_selection.json').read_text())
        t=region['tests']['fisher_purifying_CCR_gt_Mucin']
        fisher.append(dict(dataset=ds,**t,interpretation='unadjusted exploratory; codon independence not established'))
        for method,path in [('FEL',ROOT/f'results/{ds}_fel.json'),('MEME',ROOT/f'results/meme/{ds}_meme.json')]:
            raw=json.loads(path.read_text())
            settings.append(dict(dataset=ds,method=method,analysis_version=raw['analysis']['version'],
                                 settings=raw['analysis']['settings'],fit_models=list(raw['fits'])))
    write_csv('spatial_robustness.csv',spatial_rows);write_csv('spatial_autocorrelation.csv',acf_rows)
    write_csv('codon_eligibility.csv',eligibility);write_csv('missing_reference_residues.csv',absent)
    write_csv('fisher_purifying.csv',fisher)
    (OUT/'hyphy_settings.json').write_text(json.dumps(settings,indent=2)+'\n')
    power=[]
    for ds,domain in [('rsv_a',298),('rsv_b',294),('pooled_descriptive',298)]:
        for n in ([6] if ds=='pooled_descriptive' else [3]):
            for region,K in [('CCR',42),('CX3C',5)]:
                ks=np.arange(min(n,K)+1)
                rejection=stats.hypergeom.sf(ks-1,domain,K,n)<=0.05
                for odds in [1,2,3,5,10,20,50,100]:
                    mass=stats.nchypergeom_fisher.pmf(ks,domain,K,n,odds)
                    power.append(dict(dataset=ds,domain_codons=domain,region=region,region_codons=K,n_selected=n,
                                      relative_sampling_odds=odds,minimum_hits_for_rejection=int(ks[rejection][0]) if rejection.any() else 'unattainable',
                                      conditional_power=float(mass[rejection].sum()),alpha=0.05,
                                      scope='conditional on n detected sites; excludes taxa/tree/FEL detection uncertainty'))
    write_csv('conditional_enrichment_power.csv',power)
    # Exact structural window values distinguish beta from beta-alpha and document clipping.
    struct=[]
    mapping,_=build_aln_to_a2(ROOT/'results/rsv_a_prot_aligned_with_A2.fasta','M11486_A2')
    raw=json.loads((ROOT/'results/rsv_a_fel.json').read_text())['MLE']['content']['0']
    for col,a2 in mapping.items():
        if a2 is not None and 169<=a2<=189:
            r=raw[col-1];v=r[1]-r[0]
            struct.append(dict(a2_residue=a2,aln_codon_pos=col,alpha=r[0],beta=r[1],beta_minus_alpha=v,
                               clipped_at_minus3_plus3=abs(v)>3))
    write_csv('structure_window_values.csv',struct)
    print(json.dumps({'spatial':spatial_rows,'fisher':fisher,'structural_range':[min(r['beta_minus_alpha'] for r in struct),max(r['beta_minus_alpha'] for r in struct)],
                      'missing_reference':absent},indent=2))

if __name__=='__main__':main()
