"""Write/verify root-relative SHA256 manifests for the reviewed revision.
--write canonicalizes generated CSVs to repository LF endings before hashing.
Historical notebook hashes remain untouched. Raw FEL/MEME/GARD JSON are never
rewritten by this utility. Run after regenerating outputs and building PDFs.
"""
import argparse,hashlib,fnmatch
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/'notes/revision_SHA256SUMS'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def public_asset(p):
 name=p.relative_to(ROOT).as_posix()
 return not any(fnmatch.fnmatch(name,pattern) for pattern in [
  'papers/revision/Response_to_Reviewers.*','papers/revision/Cover_Letter.*',
  'notes/submission_preflight.md','notes/revision_second_pass.md','**/*secrets*'])
def main():
 ap=argparse.ArgumentParser();g=ap.add_mutually_exclusive_group(required=True);g.add_argument('--write',action='store_true');g.add_argument('--verify',action='store_true');args=ap.parse_args()
 if args.write:
  for p in (ROOT/'results').rglob('*.csv'):
   b=p.read_bytes();p.write_bytes(b.replace(b'\r\n',b'\n'))
  meme=ROOT/'results/meme';names=['flu_h3_ha_meme.json','rsv_a_meme.json','rsv_b_meme.json','flu_h3_ha_meme_sites.csv','rsv_a_meme_sites.csv','rsv_b_meme_sites.csv','summary_fel_meme_sites.csv','summary_meme_region_counts.csv']
  (meme/'SHA256SUMS').write_text(''.join(f'{digest(meme/name)}  {name}\n' for name in names))
  files=[]
  for folder in ['code','data','figures','notes','papers','results','tests']:
   for p in (ROOT/folder).rglob('*'):
    if p.is_file() and public_asset(p) and p!=MANIFEST and '__pycache__' not in p.parts and p.suffix not in ['.log','.aux','.out','.toc','.pyc']:
     files.append(p)
  files += [ROOT/'README.md',ROOT/'requirements.txt',ROOT/'requirements-revision.txt']
  MANIFEST.write_text(''.join(f'{digest(p)}  {p.relative_to(ROOT).as_posix()}\n' for p in sorted(files)))
  print('Wrote',len(files),'revision checksum entries')
 else:
  bad=[];count=0
  for line in MANIFEST.read_text().splitlines():
   expected,name=line.split('  ',1);p=ROOT/name;count+=1
   if not p.exists() or digest(p)!=expected:bad.append(name)
  if bad:raise SystemExit('Checksum mismatch: '+', '.join(bad))
  print('All',count,'revision checksums match')
if __name__=='__main__':main()
