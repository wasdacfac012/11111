from pathlib import Path
p=Path(__file__).parent
s=(p/'survive.cpp').read_text()
s=s.replace('int hs=1;while(hs<maxwidth*colcount*2)hs*=2;','int hs=1;while(hs<maxwidth*3)hs*=2;')
s=s.replace('vector<Entry>map(hs);','vector<Entry>map(hs);vector<int>link(maxwidth);vector<int>uniq(maxwidth);')
a=s.index('  for(int i=0;i<(int)states.size();i++){')
b=s.index('  expansions+=',a)
s=s[:a]+'''  EACH(ia,bb,ly.mask)for(int h=0;h<ly.k;h++)for(int j=0;j<256;j++)posterior::lookup[bb][h][j]+=ly.charge[bb][h][j];
  int ng=0;
  for(int i=0;i<(int)states.size();i++){
    U x=states[i].m;
    int z=mix(x)&(hs-1);while(map[z].stamp==t&&states[map[z].uid].m!=x)z=(z+1)&(hs-1);
    if(map[z].stamp!=t)uniq[ng++]=z,link[i]=-1;else link[i]=map[z].uid;
    map[z]={t,i};
  }
  int upto=maxwidth;float cut=1e34f;
  for(int g=0;g<ng;g++){
   int i=map[uniq[g]].uid;U x=states[i].m|ly.fresh;U force=x&ly.due;if(force&(force-1))continue;
   U available=force?force:x;
   EACH(it,b,available){
     if(ly.pred[b]&x)continue;
     int j=ly.id[b],winner=i;U na=x^bit(b);
     double val=states[i].v+cost[states[i].last][j];
     for(int a=link[i];a>=0;a=link[a]){
       double nv=states[a].v+cost[states[a].last][j];
       if(nv<val)val=nv,winner=a;
     }
     double y=posterior::base[t][b]+ly.external[b];auto m=posterior::lookup[b];
     for(int h=0;h<ly.k;h++)y+=m[h][(unsigned char)(x>>(8*h))];
     float w=val+y;
     if(w<cut)next.push_back({na,w,int(winner*64+b)});
   }
   if(next.size()>size_t(3*upto)){
     nth_element(next.begin(),next.begin()+upto,next.end(),[](auto&a,auto&b){return a.val<b.val;});
     cut=next[upto].val;next.resize(upto);
   }
  }
  ns+=ng;
''' + s[b:]
s=s.replace('if((int)next.size()>maxwidth){','if((int)next.size()>upto){').replace('next.begin()+maxwidth','next.begin()+upto').replace('next.resize(maxwidth);','next.resize(upto);')
s=s.replace('for(int t=0;t<n;t++){\n  if(sec()>end)', 'double first=sec();\n for(int t=0;t<n;t++){\n  if(sec()>end)')
s=s.replace('int upto=maxwidth;float cut=', '''int upto=maxwidth;
  if(t>=10&&sec()-first>.02){
    double rate=expansions/(sec()-first);
    upto=max(80,min(maxwidth,int((end-sec())*rate*.85/(n-t))));
    upto=min(maxwidth,upto);
  }
  float cut=''')
s=s.replace('int width=argc>1?atoi(argv[1]):7000','int width=argc>1?atoi(argv[1]):14000')
s=s.replace('for(int it=0;it<its;', 'for(int it=0;it<its;')
(p/'group.cpp').write_text(s)
