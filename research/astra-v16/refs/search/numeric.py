from concurrent.futures import ThreadPoolExecutor
import urllib.request as rq,sys,json
from pathlib import Path
import urllib.parse as up
kw=['linear ordering problem sequencing precedence constraints completion time weighted Sidney scheduling','traveling salesman problem precedence constraints time windows position dependent costs','approximate dynamic programming stochastic rollout route cost-to-go combinatorial optimization','random link traveling salesman problem mean field cavity equations assignment and matching belief propagation','pricing time dependent elementary shortest path decremental state space relaxation limited memory']
def search(q):
  try:
   rs=rq.urlopen('https://api.crossref.org/works?'+up.urlencode({'query.bibliographic':q,'rows':8}), timeout=18)
   print(rs.url,rs.status)
   if rs.status==200:
    data=rs.read()
    (Path('newsearch')/(str(kw.index(q))+'.json')).write_bytes(data)
    for i in json.loads(data)['message']['items']:
      print(q[:12],i.get('title',[''])[0], i.get('DOI'))
  except Exception as e:print(str(e)[:80])
with ThreadPoolExecutor(5)as x:list(x.map(search,kw))
