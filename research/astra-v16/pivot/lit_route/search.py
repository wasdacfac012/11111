import urllib.parse as up, urllib.request as rq
from concurrent.futures import ThreadPoolExecutor
import re,html,json
phrase='如何最快解决受限货郎担问题'
web=['https://www.bing.com/search?q=','https://www.baidu.com/s?wd=','https://www.google.com/search?q=','https://html.duckduckgo.com/html/?q=']
searches=['precedence constrained traveling salesman setup costs weighted completion time sequencing','single machine scheduling precedence sequence dependent setups weighted completion times branching','scheduling precedence forced order weighted completion time conflict graph vertex cover','setup costs single machine precedence constrained scheduling transition cost adjacency weighted completion time','robust scheduling precedence constrained completion time arc fixing lower bound']
def fetch(a):
  try:
    req=rq.Request(a,headers={'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/131.0.0.0 Safari/537.36'})
    with rq.urlopen(req,timeout=20) as x:
      b=x.read().decode('utf8','replace')
      h=[a+' '+str(x.status)]
      if 'crossref.org/'in a:
        for i in json.loads(b)['message']['items']:
          h.append(i.get('DOI','')+' '+i.get('title',[''])[0])
      else:
        heads=re.findall(r'<(?:h[1-4]|title)\b[^>]*>(.*?)</(?:h[1-4]|title)>',b,flags=re.S|re.I)
        h+=[html.unescape(re.sub('<[^>]*>','',q)).strip().replace('\n',' ')[:135]for q in heads[:8]]
      return '\n'.join(h)
  except Exception as e:return a+' '+str(e)[:100]
tasks=[s+up.quote(phrase)for s in web]+['https://api.crossref.org/works?'+up.urlencode({'query.bibliographic':s,'rows':10})for s in searches]+['https://optimization-online.org/?s='+up.quote_plus(s)for s in ['precedence constrained scheduling','weighted completion time']]
with ThreadPoolExecutor(5) as pool:
  for out in pool.map(fetch,tasks):print(out,flush=True)
