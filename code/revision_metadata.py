"""Audit frozen accession metadata and the reviewer-identified branch pair.
Fresh GenBank files are archived in results/revision/sources. Fetch them with
--fetch; existing files are reused. BLAST submission is separate and recorded.
"""
import argparse,csv,json,re,hashlib,time
from pathlib import Path
from Bio import SeqIO,Align,Phylo
from Bio.Seq import Seq
import requests
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/revision';SRC=OUT/'sources'

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--fetch',action='store_true');args=ap.parse_args()
 SRC.mkdir(parents=True,exist_ok=True); rows=[];summary={}
 for ds in ['rsv_a','rsv_b']:
  frozen={r.id:r for r in SeqIO.parse(ROOT/f'data/{ds}_nt.fasta','fasta')}
  accession=list(csv.DictReader((ROOT/f'notes/{ds}_nt_accessions.tsv').open(),delimiter='\t'))
  assert {r['accession'] for r in accession}==set(frozen)
  ids=list(frozen);fresh={}
  for start in range(0,len(ids),60):
   p=SRC/f'{ds}_genbank_{start:03d}.gb'
   if not p.exists() and args.fetch:
    r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params={'db':'nuccore','id':','.join(ids[start:start+60]),'rettype':'gb','retmode':'text','tool':'rsv-g-revision'},timeout=120);r.raise_for_status();p.write_text(r.text);time.sleep(.4)
   fresh.update({r.id:r for r in SeqIO.parse(p,'genbank')})
  for id in ids:
   r=fresh[id];source=next(f for f in r.features if f.type=='source');date=source.qualifiers.get('collection_date',[''])[0]
   m=re.search(r'(?:19|20)\d{2}',date)
   rows.append(dict(dataset=ds,accession=id,collection_date=date,collection_year=int(m.group()) if m else '',
                    organism=r.annotations.get('organism',''),length_nt=len(r.seq),
                    frozen_sequence_matches_current=str(r.seq).upper()==str(frozen[id].seq).upper(),
                    description=r.description,country=source.qualifiers.get('geo_loc_name',source.qualifiers.get('country',['']))[0]))
  subset=[r for r in rows if r['dataset']==ds];years=[r['collection_year'] for r in subset if r['collection_year']!='']
  summary[ds]={'n_fasta':len(frozen),'n_accession_list':len(accession),'n_with_collection_year':len(years),
               'collection_year_min':min(years),'collection_year_max':max(years),'n_sequence_matches':sum(r['frozen_sequence_matches_current'] for r in subset)}
  if ds=='rsv_a':
   pair=[];tree=Phylo.read(ROOT/'results/rsv_a_codon_iqtree.treefile','newick');cds={r.id:r for r in SeqIO.parse(ROOT/'data/rsv_a_cds.fasta','fasta')}
   for id in ['KC297324.1','KU955276.1']:
    r=fresh[id];features=[f for f in r.features if f.type=='CDS']
    for f in features:
     pair.append(dict(accession=id,description=r.description,organism=r.annotations.get('organism'),
                      cds_location=str(f.location),gene=f.qualifiers.get('gene'),product=f.qualifiers.get('product'),
                      protein_id=f.qualifiers.get('protein_id'),annotation_translation=f.qualifiers.get('translation'),
                      frozen_cds_translation=str(cds[id].seq.translate()),terminal_branch=tree.find_any(name=id).branch_length))
   (OUT/'outlier_annotation_audit.json').write_text(json.dumps(pair,indent=2)+'\n')
 with (OUT/'accession_metadata_audit.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 (OUT/'accession_metadata_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
 print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
