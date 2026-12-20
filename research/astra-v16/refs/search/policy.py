import urllib.parse as u, urllib.request as r, json,concurrent.futures as cf,re
def get(title):
 try:
  url='https://api.crossref.org/works?'+u.urlencode({'query.title':title,'rows':2})
  for m in json.load(r.urlopen(url,timeout=18))['message']['items']:
    print(m.get('title'),m['DOI'],[i.get('family')for i in m.get('author',[])],re.sub('<.*?>','',m.get('abstract',''))[:1500],flush=True)
 except Exception as e:print(e)
with cf.ThreadPoolExecutor(3) as p:list(p.map(get,['Rollout Algorithms for Combinatorial Optimization','Multiagent Rollout Algorithms and Reinforcement Learning','Multiagent Rollout Algorithms for Combinatorial Optimization with Local and Global Constraints']))
