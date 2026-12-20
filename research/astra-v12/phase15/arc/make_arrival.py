from pathlib import Path
D=Path(__file__).resolve().parent
src=(D/'primal.cpp').read_text().replace('// Cold prototype. Read only the raw instance.','// Development-only priced arrival exchange. Reads an additional live witness.')
src=src.replace('struct Group{Key key; L best; int head;};','struct Group{Key key; L best; int head; L adjust,rank;};')
src=src.replace('long long ne=0,ns=0;',r'''long long ne=0,ns=0;
L paid[Max],boundary[Max];int lnk[Max],rnk[Max];
void initArrival(const Seq&w,Match&ap){
 int prev=n;
 unsigned char cur[Kmax]{};
 L last=0;
 for(int j:w){
    int a=C.lane[j];
    lnk[j]=prev;rnk[prev]=j;rnk[j]=n;
    auto transition=[&](int item){
       if(raw[prev][item]==-inf)return -inf;
       L z=ap.u[prev]+ap.v[item]+raw[prev][item]+last;
       int axis=C.lane[item];
       for(int b=0;b<K;b++)if(axis!=b){
         if(val[item][b].delta[cur[b]]<=-inf)return -inf;
         z+=val[item][b].delta[cur[b]];
       }
       return z;
    };
    L ref=transition(j);
    if(ref>0||ref<=-inf)throw logic_error("reference");
    L alt=-inf;for(int b=0;b<K;b++)if(a!=b&&cur[b]<C.chains[b].size())alt=max(alt,transition(C.chains[b][cur[b]]));
    paid[j]=-ref;boundary[j]=alt==-inf?0:max<L>(0,ref-alt);
    last=0;for(int b=0;b<K;b++)if(a!=b)last+=val[j][b].drop[cur[b]];
    cur[a]++;prev=j;
 }
}''')
src=src.replace('if(hash[h]<0){hash[h]=v.g.size();v.g.push_back({key,-inf,-1});}',r'''if(hash[h]<0){
         auto taken=[&](int a){return key.v[C.lane[a]]>C.offset[a];};
         L change=paid[j];
         if(lnk[j]!=n)change+=taken(lnk[j])?boundary[j]:-boundary[j];
         if(rnk[j]!=n)change+=taken(rnk[j])?boundary[rnk[j]]:-boundary[rnk[j]];
         hash[h]=v.g.size();v.g.push_back({key,-inf,-1,p.adjust+change,-inf});
       }''')
src=src.replace('node.best=max(node.best,z);','''node.best=max(node.best,z);
       L rank=z+node.adjust;
       if(rnk[j]!=n&&key.v[C.lane[rnk[j]]]<=C.offset[rnk[j]])rank+=boundary[rnk[j]];
       node.rank=max(node.rank,rank);''')
src=src.replace('return a.best>b.best;', 'return a.rank>b.rank;')
src=src.replace('Match ap(n+1);build(ap);','''if(argc<6)return 2;
 Seq anchor(n);ifstream wi(argv[5]);for(int&i:anchor){if(!(wi>>i)||i<1||i>n)return 2;--i;}
 auto sol=eval(anchor);if(sol.bill>capB)return 2;
 best=anchor;bestV=100.L*(Q+sol.arcs.gain)/(Q+100000LL*(n-1))*expl(-(long double)sol.arcs.risk/500000-(long double)sol.bill/capB);
 H=Q+sol.arcs.gain;if(H<10000)return 3;
 Match ap(n+1);build(ap);''')
src=src.replace('ap.solve();prepare();double before=sec();','ap.solve();prepare();initArrival(anchor,ap);double before=sec();')
(D/'arrival.cpp').write_text(src)
