from pathlib import Path
root=Path(__file__).resolve().parent
s=(root/'fraction.cpp').read_text()
s=s.replace('static Row a[N],','static Row historyCost[N],a[N],').replace(']-price[t][u]-unary[t][u]',']-price[t][u]-unary[t][u]-historyCost[t][u]')
a=s.index(' T=4;');b=s.index(' if(mode==0)chain()',a)
s=s[:a]+''' T=U=8;
 if(mode==2)for(int it=0;it<9&&sec()<1.52;it++){
    if(prices(true)==neg)return 3;
    if((it==2||it==5)&&sec()<1.52)
       for(int t=0;t<n;t++)for(int u=0;u<n;u++)historyCost[t][u]+=price[t][u]+unary[t][u];
 }
'''+s[b:]
(root/'prox.cpp').write_text(s)
