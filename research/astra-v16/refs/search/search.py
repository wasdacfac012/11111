from urllib.parse import quote
import urllib.request,re,html,concurrent.futures
from pathlib import Path
query='如何最快解决受限货郎担问题'
def get(t):
    name,url=t
    try:
        r=urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=12)
        raw=r.read().decode(errors='replace');Path('newsearch/'+name+'.html').write_text(raw)
        print(name,r.status,len(raw),re.findall(r'<title[^>]*>(.*?)</title>',raw)[:1],flush=True)
        for txt in re.findall('<(?:h2|h3|a class="result__a")[^>]*>(.*?)</(?:h2|h3|a)>',raw,re.S)[:5]:
            print(name,html.unescape(re.sub('<[^>]*>','',txt))[:120],flush=True)
    except Exception as e:print(name,e)
with concurrent.futures.ThreadPoolExecutor(4) as e:
 list(e.map(get,[(name,src+quote(query))for name,src in [('bing','https://www.bing.com/search?q='),('baidu','https://www.baidu.com/s?wd='),('google','https://www.google.com/search?q='),('ddg','https://html.duckduckgo.com/html/?q=')]]))
