import json,sys,unittest
from pathlib import Path
import numpy as np
from scipy import stats
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from map_numbering_rsv import build_aln_to_a2
from revision_robustness import rbc_matrix
from apply_fdr import benjamini_hochberg

class RevisionTests(unittest.TestCase):
 def test_canonical_tail_after_reference_deletion(self):
  m,n=build_aln_to_a2(ROOT/'results/rsv_b_prot_aligned_with_A2.fasta','M11486_A2')
  self.assertEqual(n,294)
  self.assertEqual(set(range(1,299))-set(m.values()),{285,286,287,288})
  self.assertEqual(max(x for x in m.values() if x),298)
  self.assertEqual(sum(x is None for x in m.values()),42)
  self.assertEqual(sum(x is not None and 157<=x<=198 for x in m.values()),42)
 def test_a2_identity_mapping_is_complete(self):
  m,n=build_aln_to_a2(ROOT/'results/rsv_a_prot_aligned_with_A2.fasta','M11486_A2')
  self.assertEqual(n,298);self.assertEqual(set(m.values())-{None},set(range(1,299)))
  self.assertEqual(sum(x is None for x in m.values()),24)
 def test_rank_contrast_matches_mannwhitney_with_ties(self):
  values=np.array([[0,0,-1,2,0,3],[-2,-1,-1,0,0,2]],float)
  a=np.array([True,True,True,False,False,False]);b=~a
  for actual,row in zip(rbc_matrix(values,a,b),values):
   u=stats.mannwhitneyu(row[a],row[b]).statistic
   self.assertAlmostEqual(actual,2*u/9-1)
 def test_bh_against_scipy(self):
  p=[.001,.03,.05,.05,.8,1]
  np.testing.assert_allclose(benjamini_hochberg(p),stats.false_discovery_control(p))
 def test_archived_regional_counts_reproduce_from_raw_fit(self):
  for ds in ['rsv_a','rsv_b']:
   m,_=build_aln_to_a2(ROOT/f'results/{ds}_prot_aligned_with_A2.fasta','M11486_A2')
   data=json.loads((ROOT/f'results/{ds}_fel.json').read_text())['MLE']['content']['0']
   self.assertEqual(len(data),len(m))
   c=[r for col,r in enumerate(data,1) if m[col] is not None and 157<=m[col]<=198]
   mu=[r for col,r in enumerate(data,1) if m[col] is not None and 199<=m[col]<=298]
   result=json.loads((ROOT/f'results/{ds}_region_selection.json').read_text())['tests']['fisher_purifying_CCR_gt_Mucin']
   cp=sum(r[1]<r[0] and r[4]<=.05 for r in c);mp=sum(r[1]<r[0] and r[4]<=.05 for r in mu)
   t=stats.fisher_exact([[cp,len(c)-cp],[mp,len(mu)-mp]],alternative='greater')
   self.assertAlmostEqual(t.pvalue,result['p_one_sided_CCR_more_purifying'])
 def test_metadata_sequence_versions_and_counts(self):
  d=json.loads((ROOT/'results/revision/accession_metadata_summary.json').read_text())
  for ds,n in [('rsv_a',108),('rsv_b',115)]:
   self.assertEqual(d[ds]['n_fasta'],n);self.assertEqual(d[ds]['n_sequence_matches'],n)
 def test_validated_h3_reference_preserves_selected_site_coordinates(self):
  from map_numbering import build_column_to_h3
  m,name=build_column_to_h3(ROOT/'results/flu_h3_ha_prot_aligned.fasta')
  self.assertEqual(name,'U26830.1')
  self.assertEqual([m[col] for col in [66,161,183,219,287]],[50,135,157,193,261])
  self.assertEqual(set(m.values())-{None},set(range(1,330)))
 def test_changed_structured_abstract_is_marked(self):
  from revision_build import marked_source
  source='\\begin{document}\n\\noindent\\textbf{Results:} Newly revised abstract.\n\\end{document}\n'
  marked=marked_source(source)
  self.assertIn(r'{\color{blue} \noindent\textbf{Results:} Newly revised abstract.\par}',marked)
 def test_main_rsv_site_claims_against_raw_outputs(self):
  for ds,expected_fel,expected_meme in [('rsv_a',4,8),('rsv_b',3,7)]:
   mapping,_=build_aln_to_a2(ROOT/f'results/{ds}_prot_aligned_with_A2.fasta','M11486_A2')
   for method,path,expected in [('FEL',ROOT/f'results/{ds}_fel.json',expected_fel),('MEME',ROOT/f'results/meme/{ds}_meme.json',expected_meme)]:
    raw=json.loads(path.read_text());rows=raw['MLE']['content']['0']
    pcol=next(i for i,h in enumerate(raw['MLE']['headers']) if h[0]=='p-value')
    q=stats.false_discovery_control([r[pcol] for r in rows])
    selected=[i for i,r in enumerate(rows) if r[pcol]<=.05 and (method=='MEME' or r[1]>r[0])]
    self.assertEqual(len(selected),expected)
    self.assertFalse(any(q[i]<=.05 for i in selected))
    self.assertFalse(any(mapping[i+1] is not None and 182<=mapping[i+1]<=186 for i in selected))
    if method=='FEL':
     mapped=[mapping[i+1] for i in selected if mapping[i+1] is not None]
     self.assertEqual(len(mapped),3)
     self.assertTrue(all(199<=pos<=298 for pos in mapped))


class SimulationMaskTests(unittest.TestCase):
 def test_ambiguous_codon_does_not_create_artificial_stop(self):
  from revision_sequence_power import mask_codon
  self.assertEqual(mask_codon('TAC','CAR'),'---')
  self.assertEqual(mask_codon('TAC','---'),'---')
  self.assertEqual(mask_codon('TAC','CAA'),'TAC')
 def test_partial_gap_is_wholly_missing(self):
  from revision_sequence_power import mask_codon
  self.assertEqual(mask_codon('GGA','G-A'),'---')
 def test_coverage_grid_retains_all_declared_comparisons(self):
  import csv
  with (ROOT/'results/revision/rate_occupancy_sensitivity.csv').open() as handle:
   rows=list(csv.DictReader(handle))
  self.assertEqual(len(rows),24)
  for ds in ['rsv_a','rsv_b']:
   self.assertEqual({float(r['minimum_occupancy']) for r in rows if r['dataset']==ds},{0,.9,.95,1})

if __name__=='__main__':unittest.main()
