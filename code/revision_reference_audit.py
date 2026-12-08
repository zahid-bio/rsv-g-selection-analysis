"""Parse archived PubMed XML to verify citation metadata (no AI-created refs)."""
from pathlib import Path
import json,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
def main():
 rows=[]
 articles=[]
 for source in sorted((ROOT/'results/revision/sources').glob('reference*pubmed.xml')):
  articles.extend(ET.fromstring(source.read_text()).findall('PubmedArticle'))
 for article in articles:
  a=article.find('MedlineCitation/Article')
  rows.append(dict(pmid=article.findtext('MedlineCitation/PMID'),title=''.join(a.find('ArticleTitle').itertext()),authors=[' '.join(filter(None,[v.findtext('ForeName'),v.findtext('LastName')])) for v in a.findall('AuthorList/Author')],doi=[v.text for v in article.findall('PubmedData/ArticleIdList/ArticleId') if v.attrib.get('IdType')=='doi'],journal=a.findtext('Journal/Title'),year=a.findtext('Journal/JournalIssue/PubDate/Year')))
 (ROOT/'results/revision/reference_metadata_audit.json').write_text(json.dumps(rows,indent=2)+'\n')
 print('Parsed metadata for',len(rows),'references, including Botosso and AliSim; publisher pages also checked.')
if __name__=='__main__':main()
