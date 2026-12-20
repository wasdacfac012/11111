from urllib.request import urlopen,Request
from urllib.parse import quote
import json,re,html,concurrent.futures
queries=['tensor train dynamic programming optimization shortest path scheduling',
         'tensor network dynamic programming combinatorial optimization routing traveling salesman',
         'state aggregation approximate dynamic programming precedence constrained machine sequencing',
         'tensor cross interpolation high-dimensional Bellman value functions']
def run(q):
 idx,t=q
 try:
  url='https://api.crossref.org/works?rows=5&query.bibliographic='+quote(t)
  v=json.load(urlopen(Request(url,headers={'User-Agent':'AstraICPC/1.0 research'}),timeout=15))
  output=[]
  for r in v['message']['items']:
   title=html.unescape(r['title'][0]);abstract=html.unescape(re.sub(r'<[^>]+>','',r.get('abstract','')))
   output.append((r['DOI'],title,abstract[:1000]))
  return (t,output)
 except Exception as e:return (t,str(e))
with concurrent.futures.ThreadPoolExecutor(2)as pool:
 for q,v in pool.map(run,enumerate(queries)):
  print(q);print(v)
