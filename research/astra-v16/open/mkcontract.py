from pathlib import Path
s=Path('multi.hpp').read_text()
s=s.replace('namespace multi16','namespace contract16').replace('Arbitrary-parent common-order ZDD over maximal antichains','Conditioned block order ZDD over maximal antichains')
i=s.index('  int prepare(');j=s.index('    m=0;Bits mask',i)
s=s[:i]+'''  bitset<M> locked;
  int which[M];
  int prepare(const vector<Seq>& P,bool merge=true){
    if(P.empty())return -1;
    auto&A=P.front();
'''+s[j:]
s=s.replace('follow[A[i-1]]!=A[i]', '!locked[i]').replace('auto& q=block[m];q.last=A[i];','auto& q=block[m];q.last=A[i];which[A[i]]=m;')
i=s.index('    for(int x=1;x<=m;x++)down[x]=mask;');j=s.index('    for(int x=1;x<=m;x++){',i)
s=s[:i]+'''    // Contracted order stays topological. Add any pair order implied
    // by the two start windows, then inherit lower sets transitively.
    for(int x=1;x<=m;x++){
      auto&z=block[x];down[x]={};add(down[x],x);
      for(int i=begin[x];i<begin[x]+z.size;i++)
         for(int t:pre[order[i]])if(which[t]!=x)add(down[x],which[t]);
      for(int y=1;y<x;y++)if(z.lo+z.size>block[y].hi||has(down[x],y))
         down[x]=unite(down[x],down[y]);
    }
'''+s[j:]
s=s.replace('  int number(','''  Seq threshold(const Seq& ref,const Seq& ranking,int limit,double stop){
     int lo=0,hi=n-1;until=stop;cap=min(limit,3000000);
     const vector<Seq> P{ref};
     while(lo<hi&&sec()<until){
        int k=(lo+hi)/2;locked.reset();for(int j=0;j<k;j++)locked.set(ranking[j]);
        if(prepare(P)<0)lo=k+1;
        else hi=k;
     }
     if(sec()>=until)return {};
     locked.reset();for(int j=0;j<hi;j++)locked.set(ranking[j]);
     if(!solve(P,stop,limit))return {};
     return route;
  }
  int number(''')
Path('contract.hpp').write_text(s)
