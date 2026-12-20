import re,json,html
from urllib.request import Request,urlopen
for doi in ('10.1007/BF02085641','10.1016/j.orl.2020.01.009','10.1016/j.eswa.2023.122315'):
 print(doi)
 try:
    res=json.load(urlopen(Request('https://api.openalex.org/works/https://doi.org/'+doi,headers={'User-Agent':'AstraResearch/1.0'}),timeout=12))
    m=res['abstract_inverted_index']or{}
    print(res['display_name'],' '.join(x for i,x in sorted((k,t)for t,v in m.items() for k in v))[:2900])
 except Exception as e: print('Openalex',e)
 if '1007' in doi:
    try:
       body=urlopen(Request('https://link.springer.com/article/'+doi,headers={'User-Agent':'Mozilla/5.0'}),timeout=15).read().decode()
       print(html.unescape(re.sub(r'<[^>]+>',' ',body[body.index('id="Abs1"'):][:4800]))[:1600])
    except Exception as e:print('Springer',e)
