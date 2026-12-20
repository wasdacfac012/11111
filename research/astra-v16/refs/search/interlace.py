from concurrent.futures import ThreadPoolExecutor
import urllib.request as rq,sys,json
from pathlib import Path
import urllib.parse as up
kw=['Eulerian circuits transition costs Hamiltonian cycle cover patching directed traveling salesman','quadratic assignment TSP reformulation linearization rank constraints time windows','traveling salesman precedence constraints minimum latency routing minimum linear ordering','interlace polynomial circuit partition delta matroid optimization weighted']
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
