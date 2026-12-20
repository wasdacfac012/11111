from concurrent.futures import ThreadPoolExecutor
import urllib.request as rq,sys,json
from pathlib import Path
import urllib.parse as up
kw=['constrained traveling salesman problem rollout algorithms dynamic programming feasibility','sequential ordering problem dynamic programming restricted neighborhoods','approximate dynamic programming rollout combinatorial optimization pilot method','traveling salesman problem precedence constrained look-ahead dynamic programming']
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
