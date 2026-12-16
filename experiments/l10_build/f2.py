# L10, materialize directed boundary data once for all pairs involving the same cut.
rep('namespace routing{', '#pragma GCC optimize("O3")\nnamespace routing{')
a=s.index('auto push=[&](int a,int b,int d) __attribute__')
b=s.index('if constexpr(mode<2){',a)
orig=s[a:b]; finish=orig[orig.index('if(val+.3*temperature'):orig.rindex('};')]
intro='''auto award=[&](int a,int b,int d,int u,int v,I64 delta,double val){
'''
finish=finish.replace('Move mv{a,b,b,d};Sol tsol;','''int l=p.at(a-1),x=p.seq[a],m=p.seq[b-1],y=p.seq[b],h=p.seq[d-1],t=p.at(d);
Move mv{a,b,b,d};Sol tsol;''')
s=s[:a]+intro+finish+'''};\n'''+orig[:orig.index('if(val+.3*temperature')]+'''award(a,b,d,u,v,delta,val);
};
'''+s[b:]
splice('auto join=[&](int u,int v){\nif(k<u&&u<v)push(k,u,v);','}else{\nint L=z?7:10;', r'''struct Side{
 int i,l,r;
 float old,fresh;
 Load off;
};
int last=p.at(k-1),head=p.at(k);float old=info[last][head].c;
auto load=[&](int i,bool left){
 int l=p.at(i-1),r=p.at(i);
 return Side{i,l,r,info[l][r].c,left?info[last][r].c:info[l][head].c,p.pref[i]-p.pref[k]};
};
auto testPair=[&](const Side& L,const Side& R) __attribute__((always_inline)){
 int i=L.i,jj=R.i;
 int a,b,d;
 if(k<i&&i<jj)a=k,b=i,d=jj;
 else if(i<jj&&jj<k)a=i,b=jj,d=k;
 else if(jj<k&&k<i)a=jj,b=k,d=i;
 else return;
 if constexpr(mode==0)if(a+d-b>Hi[p.seq[a]]||Lo[p.seq[b]]>a)return;
 auto& e=info[L.l][R.r];
 if(e.mark==stamp)return;
 I64 delta=0;
 if constexpr(mode==1){
  delta=flip(L.off,R.off);
  if(p.value.bill+delta>capB)return;
 }
 double q;
 if(a==k)q=base+L.fresh+e.c+R.fresh-old-L.old-R.old;
 else if(d==k)q=base+e.c+R.fresh+L.fresh-L.old-R.old-old;
 else q=base+R.fresh+L.fresh+e.c-R.old-old-L.old;
 q-=delta*invB;
 double val=q+keepOpen*e.gap-rent*(p.value.bill+delta-root.value.bill);
 if(val+.3*temperature>nw3)award(a,b,d,L.l,R.r,delta,val);
};
Side left[50],right[50];
for(int y=0;y<B;y++)right[y]=load(b[y],false);
for(int x=0;x<A;x++){
 left[x]=load(a[x],true);
 for(int y=0;y<B;y++)testPair(left[x],right[y]);
}
for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){
 int v=a[x]+t;
 if(v<=n&&!G[v])testPair(left[x],load(v,false));
}
for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){
 int u=b[y]-t;
 if(u>=0&&!F[u])testPair(load(u,true),right[y]);
}
''')
# Copy active range directly from parent instead of first copying and then rotating.
rep('void apply(Move m,Sol trial){', '''void inherit(const Tour& src,Move m,Sol trial){
 auto [a,b,c,d]=m;
 seq.resize(n);
 const int* y=src.seq.data();int* x=seq.data();
 memcpy(x,y,a*sizeof(*x));
 memcpy(x+a,y+c,(d-c)*sizeof(*x));
 if(c>b)memcpy(x+a+d-c,y+b,(c-b)*sizeof(*x));
 memcpy(x+a+d-b,y+a,(b-a)*sizeof(*x));
 memcpy(x+d,y+d,(n-d)*sizeof(*x));
 memcpy(pos,src.pos,n*sizeof(*pos));
 memcpy(pref,src.pref,(a+1)*sizeof(*pref));
 memcpy(pref+d+1,src.pref+d+1,(n-d)*sizeof(*pref));
 rebuild(a,d);value=trial;cap=src.cap;nw12=src.nw12;
 if(value.beats(bestSol)||value.bill<cheap.bill) keep(seq);
}
void apply(Move m,Sol trial){''')
rep('auto& row=item.r;row=z?layer[p.who].r:root;\nrow.apply(p.m,p.v);','auto& row=item.r;row.inherit(z?layer[p.who].r:root,p.m,p.v);')
rep('r=root;\ndouble paidNow=paid,nextPaid=0;','double paidNow=paid,nextPaid=0;')
area('int cut=rnd(n+1);','struct Item{\nTour r;',lambda x:x.replace('r.at(', 'root.at(').replace('r.pos[','root.pos[').replace('r.cap=capB+capB/800;\nr.nw12=3;','').replace('if(rate>1||((runway||!narrow)&&rnd(8))){','bool beam=rate>1||((runway||!narrow)&&rnd(8));\nif(beam){'))
rep('}else\nfor(int t=0;t<depth&&sec()<stop;t++){','''}else{
r=root;r.cap=capB+capB/800;r.nw12=3;
for(int t=0;t<depth&&sec()<stop;t++){''')
rep('if(!freeRun&&tries%87==0)combine(ans,r.seq,rnd(2),stop);','}\nif(!freeRun&&tries%87==0)combine(ans,beam?root.seq:r.seq,rnd(2),stop);')
# Ensure trace tools count all block changes in this implementation.
