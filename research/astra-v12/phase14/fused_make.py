#!/usr/bin/env python3
"""Independent Tide + original mixed branches, single source/process.
Every textual change to old V11 segments is guarded. No old file edited."""
from pathlib import Path
P=Path(__file__).resolve().parent
root=P.parent
tide=(P/'AstraTide.cpp').read_text()
v11=(root/'old/Astra_V11.cpp').read_text()
def rep(s,a,b):
 assert s.count(a)==1,(a,s.count(a))
 return s.replace(a,b)
parts=[]
for i in range(1,5):
 a='#if ASTRA_PART == 1\n' if i==1 else f'#elif ASTRA_PART == {i}\n'
 b=f'#elif ASTRA_PART == {i+1}\n' if i<4 else '\n#else\n#error "Select ASTRA_PART'
 part=v11.split(a,1)[1].split(b,1)[0]
 part=rep(part,'#include <bits/stdc++.h>\n','')
 if i==3:part=rep(part,'#include <immintrin.h>\n','')
 part=rep(part,'inline const auto start=Clock::now();','inline auto start=Clock::now();')
 # Keep original writeBest self-audit; only suppress the printing. Tide
 # performs final original validation and emits exactly one permutation.
 part=rep(part,' for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?\'\\n\':\' \');','')
 name='fused_part'+str(i)
 entry='int main(int argc,char** argv){' if i==3 else 'int main(int argc,char**argv){'
 part=rep(part,entry,'int entry(int argc,char**argv){')
 # Common strict parsed data copied, not re-read. Retain original branch guard.
 if i==1:part=rep(part,'AstraTextReader read;\n if(!read.load()||!read.finish()||!flat)return 2;','if(!flat)return 2;')
 elif i==2:part=rep(part,'AstraTextReader read;\n if(!read.load()||!read.finish()||!freeRun)return 2;','if(!freeRun)return 2;')
 elif i==3:part=rep(part,'AstraTextReader input;\n   if(!input.load()||!input.finish())return 2;','')
 else:part=rep(part,'AstraTextReader read;\n if(!read.load()||!read.finish())return 2;','')
 flags='#pragma GCC push_options\n'
 if i==1:flags+='#pragma GCC optimize ("O3","fast-math")\n'
 elif i==2:flags+='#pragma GCC optimize ("O3","fp-contract=fast")\n#if defined(__x86_64__) && defined(__GNUC__)\n#pragma GCC target("prefer-vector-width=512")\n#endif\n'
 elif i==3:flags+='#pragma GCC optimize ("O3")\n'
 else:flags+='#pragma GCC optimize ("O3")\n' 
 # This can differ in generated instructions across compiler versions;
 # preserve branch equations, original parameter schedule and RNG.
 copy=r'''
vector<int> invoke(double budget,uint64_t seed) {
 using namespace routing;
 start=Clock::now();
 n=::routing::n;Q=::routing::Q;edges=::routing::edges;
 capB=::routing::capB;fixedBill=::routing::fixedBill;invB=::routing::invB;
 flat=::routing::flat;freeRun=::routing::freeRun;topo=::routing::topo;
 for(int i=0;i<n;i++){
   Lo[i]=::routing::Lo[i];Hi[i]=::routing::Hi[i];
   job[i]={::routing::job[i].tok,::routing::job[i].fee};
   pre[i]=::routing::pre[i];post[i]=::routing::post[i];
   preds[i]=::routing::preds[i];succs[i]=::routing::succs[i];
   for(int j=0;j<n;j++)arc[i][j]={::routing::arc[i][j].gain,::routing::arc[i][j].risk};
 }
 string t=to_string(budget),s=to_string(seed);
 char exe[]="fused",a[]="auto",b[]="2.35";char* argv[]={exe,a,t.data(),s.data(),b,nullptr};
 int ret=entry(5,argv);
 return ret==0&&valid()?ans:vector<int>{};
}
'''
 parts.append(flags+'namespace '+name+' {\n'+part+copy+'\n}\n'+('#undef FINAL_BUILD\n' if i==3 else '')+'#pragma GCC pop_options\n')
dispatch=r'''
namespace fused_dispatch {
// Same structural classifier formula as phase12/baseline_classify.cpp.
// Exact original source parser has already propagated windows/closures.
int selected=-1;
int classify() {
 using namespace routing;
 if(n<=18)return 0;
 if(flat)return 1;
 if(freeRun)return 2;
 long long volume=0,smith=fixedBill;int active=0;
 int delta[Max+1]{};
 for(int i=0;i<n;i++){
   volume+=Hi[i]-Lo[i]+1;++delta[Lo[i]];--delta[Hi[i]+1];
   for(int j=0;j<i;j++)smith+=min(job[i].tok*job[j].fee,job[j].tok*job[i].fee);
 }
 for(int i=0,s=0;i<n;i++)active=max(active,s+=delta[i]);
 vector<int> prev(n,-1),next(n,-1),mark(n);
 auto aug=[&](auto&& self,int u,int k)->bool{
   if(mark[u]==k)return false;mark[u]=k;
   for(int v:post[u])if(prev[v]==-1){prev[v]=u;return true;}
   for(int v:post[u])if(self(self,prev[v],k)){prev[v]=u;return true;}
   return false;
 };
 for(int k=0;k<n;k++)aug(aug,topo[k],k+1);
 for(int u=0;u<n;u++)if(prev[u]>=0)next[prev[u]]=u;
 int chains=0,longest=0;
 for(int u:topo)if(prev[u]<0){int len=0;++chains;for(int v=u;v>=0;v=next[v])++len;longest=max(longest,len);}
 double span=double(volume)/(double(n)*n),ratio=double(smith)/capB;
 if(edges&&n>=100&&span>.28&&chains>=2&&chains<=16&&longest<=121&&ratio<.976)return 3;
 if(edges&&ratio>=.996&&active>64)return 4;
 return 0;
}
const char* name(int b){const char* x[]={"v10repo","flat","free","lattice","tight"};return b>=0&&b<=4?x[b]:"none";}
vector<int> run(double budget,uint64_t seed){
 switch(selected){
   case 1:return fused_part1::invoke(budget,seed);
   case 2:return fused_part2::invoke(budget,seed);
   case 3:return fused_part3::invoke(budget,seed);
   case 4:return fused_part4::invoke(budget,seed);
   default:return {};
 }
}
}
'''
anchor='namespace warm_single {'
tide=rep(tide,anchor,'#if defined(__x86_64__) && defined(__GNUC__)\n#include <immintrin.h>\n#endif\n'+'\n'.join(parts)+dispatch+'\n'+anchor)
tide=rep(tide,'void mature(double budget,uint64_t seed){','''void mature(double budget,uint64_t seed){
 if(fused_dispatch::selected>0){
   auto p=fused_dispatch::run(budget,seed);
   if(!p.empty())take(p);
   return;
 }
''')
tide=rep(tide,' astra_chain::cover();\n int width=',' fused_dispatch::selected=fused_dispatch::classify();\n cerr<<"fused branch="<<fused_dispatch::name(fused_dispatch::selected)<<"\\n";\n astra_chain::cover();\n int width=')
(P/'fused.cpp').write_text('// V14 independent fused Tide + mixed branches; not formal frozen Tide.\n'+tide)
