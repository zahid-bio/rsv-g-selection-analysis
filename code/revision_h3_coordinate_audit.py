"""Validate the fixed H3 numbering reference against archived UniProt P03437."""
import json
from pathlib import Path
from Bio import SeqIO,Align
ROOT=Path(__file__).resolve().parents[1]
def main():
 canonical=SeqIO.read(ROOT/'results/revision/sources/h3_P03437.fasta','fasta')
 reference=next(r for r in SeqIO.parse(ROOT/'results/flu_h3_ha_prot_aligned.fasta','fasta') if r.id=='U26830.1')
 seq=str(reference.seq).replace('-','');aligner=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-8,extend_gap_score=-1)
 a=aligner.align(str(canonical.seq),seq)
 assert len(a)==1
 assert a[0].aligned.tolist()==[[[0,566]],[[0,566]]], 'Reference-relative indel would invalidate simple precursor offset'
 result={'dataset_reference':reference.id,'curated_reference':'UniProt P03437; A/Aichi/2/1968 H3N2','precursor_length':566,'signal_peptide_offset':16,'mature_HA1_length':329,'optimal_alignment_unique':True,'reference_relative_indels':0,'effect_on_archived_coordinates':'none; explicit named reference replaces implicit fewest-gap choice'}
 (ROOT/'results/revision/h3_coordinate_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
if __name__=='__main__':main()
