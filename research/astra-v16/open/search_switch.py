from urllib.request import Request,urlopen
from urllib.parse import quote
import re,html,json,time
q=quote("如何最快解决受限货郎担问题")
for source in ('https://www.bing.com/search?q=','https://www.google.com/search?q=','https://www.baidu.com/s?wd='):
 try:
  p=urlopen(Request(source+q,headers={'User-Agent':'Mozilla/5.0'}),timeout=10)
  s=p.read().decode(errors='ignore')
  print(source,q,p.status)
  print('title',re.findall(r'<title[^>]*>(.*?)</title>',s,re.S|re.I)[:1])
  for h in re.findall(r'<h[23][^>]*>(.*?)</h[23]>',s,re.S|re.I)[:7]:
   print(html.unescape(re.sub(r'<[^>]*>','',h))[:150])
 except Exception as e:print(source,e)
for q in ['sequential ordering problem asymmetrical traveling salesman precedence constraints dynamic programming',
          'approximate dynamic programming nonlinear scheduling machine neural value function',
          'tensor train approximation value functions control']:
 time.sleep(3)
 try:
  q=quote(q)
  p=urlopen(Request('https://api.crossref.org/works?rows=5&query.title='+q,headers={'User-Agent':'AcademicResearch/1.0'}),timeout=15)
  v=json.load(p)
  for r in v['message']['items']:print(r['title'][0][:180],r['DOI'],html.unescape(re.sub(r'<[^>]+>','',r.get('abstract','')))[:600])
 except Exception as e:print(e)
