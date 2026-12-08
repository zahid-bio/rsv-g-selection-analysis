"""Build clean/blue-marked manuscripts, response and cover PDFs with Tectonic.
Run from any directory: python code/revision_build.py --tectonic /path/to/tectonic
Use --include-letters for locally held journal correspondence (not published).
Original baseline is immutable git commit 7e99fbf. Blue marks changed text;
complete replacement tables and revised figures are identified as revised.
"""
import argparse,subprocess,re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'papers/revision'
def marked_source(source):
 baseline=subprocess.check_output(['git','show','7e99fbf:papers/RSV_G_SELECTION_PAPER.tex'],cwd=ROOT,text=True)
 old=set(baseline.splitlines());lines=[];in_document=False
 for line in source.splitlines():
  if line==r'\begin{document}':in_document=True
  if line not in old and line.strip():
   if in_document and line.startswith(r'\noindent'):
    line=r'{\color{blue} '+line+r'\par}'
   elif line.startswith(r'\title{') or (in_document and line.startswith((r'\section{',r'\subsection{',r'\section*{',r'\subsection*{',r'\caption{'))):
    pos=line.index('{');line=line[:pos+1]+r'\color{blue} '+line[pos+1:]
   elif in_document and line.startswith(r'\item '):
    line=r'\item {\color{blue} '+line[6:]+'}'
   elif in_document and not line.startswith(('\\','%')) and not (' & ' in line):
    line=r'{\color{blue} '+line+r'\par}'
  lines.append(line)
 text='\n'.join(lines)+'\n'
 def mark_table(match):
  block=match.group(0)
  return block if block in baseline else block.replace(r'\begin{table}[H]',r'\begin{table}[H]'+"\n"+r'\color{blue}',1)
 text=re.sub(r'\\begin\{table\}\[H\].*?\\end\{table\}',mark_table,text,flags=re.S)
 text=text.replace(r'{\small\textbf{Graphical abstract}}',r'{\small\textbf{\color{blue} Graphical abstract (revised)}}')
 return '\\def\\MARKED{1}\n'+text

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--tectonic',default='tectonic');ap.add_argument('--include-letters',action='store_true');args=ap.parse_args()
 OUT.mkdir(parents=True,exist_ok=True)
 source=(ROOT/'papers/RSV_G_SELECTION_PAPER.tex').read_text()
 variants={'RSV_G_Revision_Clean':source,'RSV_G_Revision_Marked':marked_source(source)}
 if args.include_letters:
  for name in ['Response_to_Reviewers','Cover_Letter']:
   variants[name]=(OUT/(name+'.tex')).read_text()
 for name,content in variants.items():
  # Tectonic resolves graphics relative to root input, unlike pdflatex cwd.
  temp=ROOT/f'{name}.tex';temp.write_text(content)
  try:
   subprocess.run([args.tectonic,'--keep-logs','-o',str(OUT),str(temp)],cwd=ROOT,check=True)
  finally:temp.unlink(missing_ok=True)
 (OUT/'RSV_G_Revision_Marked.tex').write_text(variants['RSV_G_Revision_Marked'])
 print('Built',len(variants),'PDFs in',OUT)
if __name__=='__main__':main()
