from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
src=r'''// Independent exhaustive certificate check on arbitrary directed nonnegative charges.
#include <bits/stdc++.h>
using namespace std;
using Seq=vector<int>;
using L=long long;
constexpr int Max=501;
int n=7;
'''+Path('audit.cpp').read_text().split('struct Meter')[0]+r'''
int main(){
 mt19937 gen(842602);
 long long routes=0,prefixes=0,strict=0,overcharge=0;
 Seq axis{0,0,0,1,1,2,2};vector<Seq> T{{0,1,2},{3,4},{5,6}};
 for(int it=0;it<250;it++){
    Money d(n+1,vector<L>(n+1));
    for(auto &a:d)for(auto &v:a)v=gen()%80;
    Money m=d;
    vector<Kernel> K,R;
    Seq order{0,1,2};shuffle(order.begin(),order.end(),gen);
    for(int i:order)K.emplace_back(i,T[i],axis,d,false),R.emplace_back(i,T[i],axis,m,true);
    Seq p{0,0,0,1,1,2,2};
    L opt=LLONG_MAX;
    do{
       routes++;int x=n;Seq k(3);L total=0;
       for(int j:p){int y=T[j][k[j]++];total+=d[y][x];x=y;}
       total+=d[n][x];opt=min(opt,total);
       x=n;k.assign(3,0);L u=total;
       for(int s=0;s<=n;s++){
          L a=0,b=0,c=0;
          for(int r=0;r<3;r++){
             L v=K[r](x,k[order[r]]);a=max(a,v);c+=v;b+=R[r](x,k[order[r]]);
          }
          assert(a<=u&&b<=u);prefixes++;strict+=b>a;overcharge+=c>u;
          if(s==n)break;
          int y=T[p[s]][k[p[s]]++];u-=d[y][x];x=y;
       }
    }while(next_permutation(p.begin(),p.end()));
 }
 cout<<routes<<' '<<prefixes<<' '<<strict<<' '<<overcharge<<'\n';
}
'''
with TemporaryDirectory()as td:
    app=Path(td)/"test"
    subprocess.run(['g++','-std=c++17','-O2','-x','c++','-','-o',app],input=src,text=True,check=True)
    subprocess.run([app],check=True)
