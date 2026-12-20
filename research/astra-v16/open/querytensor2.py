import urllib.request as ur,urllib.parse as p,json,time
for q in ['tensor train dynamic programming','tensor networks dynamic programming','tensor cross interpolation combinatorial optimization']:
 v='https://api.openalex.org/works?per_page=7&select=title,doi,publication_year&search='+p.quote(q)
 try:
  o=json.load(ur.urlopen(v,timeout=10))
  print(q)
  for sub in o['results']: print(sub)
 except Exception as e:print(e)
 time.sleep(1)
