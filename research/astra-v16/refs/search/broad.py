import urllib.parse as u,urllib.request as r, json,concurrent.futures,re,html
qs=['受限旅行商问题 前驱约束 精确算法', 'sequential ordering problem precedence constraints lower bounds branch and bound dynamic programming', 'precedence-constrained scheduling weighted completion time time indexed relaxation state space', 'Lagrangian relaxation decision diagrams sequential ordering problem shortest path']
def run(it):
 i,s=it
 for k,url in [('search','https://www.bing.com/search?q='+u.quote(s)),('papers','https://api.crossref.org/works?rows=6&query.bibliographic='+u.quote(s))]:
  try:
   out=r.urlopen(url,timeout=18).read().decode(errors='ignore')
   open('newsearch/%s%d.txt'%(k,i),'w').write(out)
   if k=='papers':
    for t in json.loads(out)['message']['items']:
     print(i,t.get('title',[''])[0][:110],t['DOI'])
   else:
    for t in re.findall(r'<h2[^>]*>(.*?)</h2>',out,re.S)[:5]:print(i,k,html.unescape(re.sub('<[^>]*>','',t))[:98])
  except Exception as e:print(i,e)
with concurrent.futures.ThreadPoolExecutor(4) as p:list(p.map(run,enumerate(qs)))
