"""Re-run/retrieve the public-sequence RefSeq BLAST identity audit.
Submit only when explicitly rerunning: --submit. Otherwise retrieve archived
request IDs (NCBI expires remote results); raw XML remains the audit record.
Respect NCBI: at most one retrieval per RID per minute; this script never polls
in a loop. Query sequences are the archived public accession-version FASTAs.
"""
import argparse,json,re
from pathlib import Path
import requests
from Bio import SeqIO
from Bio.Blast import NCBIXML
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/revision';SRC=OUT/'sources'
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--submit',action='store_true');args=ap.parse_args()
 records={r.id:r for r in SeqIO.parse(ROOT/'data/rsv_a_nt.fasta','fasta')}
 for accession in ['KC297324.1','KU955276.1']:
  request=SRC/f'{accession}_blast_request.json';xml=SRC/f'{accession}_blast.xml'
  if args.submit:
   params={'CMD':'Put','PROGRAM':'blastn','DATABASE':'refseq_rna','QUERY':str(records[accession].seq),
           'MEGABLAST':'on','HITLIST_SIZE':5,'FORMAT_TYPE':'XML'}
   r=requests.get('https://blast.ncbi.nlm.nih.gov/Blast.cgi',params=params,timeout=120);r.raise_for_status()
   rid=re.search(r'RID = (\S+)',r.text)
   if not rid:raise RuntimeError('NCBI did not return a request ID')
   request.write_text(json.dumps(dict(accession=accession,rid=rid.group(1),database='refseq_rna',
                                    program='blastn',megablast='on',url='https://blast.ncbi.nlm.nih.gov/Blast.cgi'),indent=2)+'\n')
   print('Submitted',accession,'RID',rid.group(1));continue
  if not xml.exists():
   d=json.loads(request.read_text());r=requests.get(d['url'],params={'CMD':'Get','RID':d['rid'],'FORMAT_TYPE':'XML'},timeout=120);r.raise_for_status()
   if '<BlastOutput' not in r.text:print(accession,'not ready; retrieve later');continue
   xml.write_text(r.text)
  with xml.open() as f:record=NCBIXML.read(f)
  hits=[]
  for alignment in record.alignments:
   h=alignment.hsps[0]
   hits.append(dict(hit=alignment.hit_def,accession=alignment.accession,identity=h.identities,
                    aligned_length=h.align_length,query_start=h.query_start,query_end=h.query_end,
                    query_length=record.query_length,evalue=h.expect))
  (OUT/f'{accession}_blast_summary.json').write_text(json.dumps(hits,indent=2)+'\n')
  print(accession,hits[0])
if __name__=='__main__':main()
