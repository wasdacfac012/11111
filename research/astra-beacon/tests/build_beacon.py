"""Bake single-process F15 + narrow Tide research hybrid from pinned, unmodified inputs."""
from pathlib import Path
import sys,re
t,f,o=map(Path,sys.argv[1:])
s=t.read_text();g=f.read_text()
left=s.index('namespace warm_v10r{')
right=s.index('\nnamespace astra_chain {',left)
src=g[g.index('namespace routing{'):g.rindex('}int main()')+1]
src=src.replace('namespace routing{','namespace beacon_f15 {\nusing astra17compat::countr_zero;',1)
src=src.replace('const auto yF=xa::now();','auto yF=xa::now();',1)
# F15 upstream hardcoded the multi-chain beam stage deadlines. When used as
# an inner stage honor its own wall allocation (no changes at full 4.14 s).
assert src.count("sec()<2.85;z++")==1
assert src.count("1.,3.15,z==1")==1
src=src.replace("sec()<2.85;z++","sec()<min(2.85,bA-.25);z++").replace("1.,3.15,z==1","1.,min(3.15,bA-.045),z==1")
# Import F15 confined to its namespace, uninject includes/pragmas into Tide.
f15='#define kA double\n#define kB return\n'+src+'\n#undef kB\n#undef kA\n'
s=s[:left]+f15+s[right:]
a=s.index('void mature(double budget,uint64_t seed){')
b=s.index('void rolling(double goal){',a)
s=s[:a]+'''long double anchor_points=-1;
double mature_seconds=0;
int broad_certificate(){
 std::vector<int> chosen;
 for(int u:routing::topo){
   bool admissible=true;
   for(int v:chosen)if(routing::preds[u][v]||routing::succs[u][v]){admissible=false;break;}
   if(admissible){chosen.push_back(u);if(chosen.size()==5)return 5;}
 }
 return int(chosen.size());
}
void mature(double budget,uint64_t seed){
 using namespace beacon_f15;
 double start=routing::sec();
 n=routing::n;Q=routing::Q;aB=routing::capB;bd=routing::fixedBill;br=1./aB;
 be=routing::flat;bh=routing::freeRun;cY=routing::topo;
 for(int i=0;i<n;++i){
  Lo[i]=routing::Lo[i];Hi[i]=routing::Hi[i];job[i]={routing::job[i].tok,routing::job[i].fee};
  pre[i]=routing::pre[i];cd[i]=routing::post[i];cf[i]=routing::preds[i];cP[i]=routing::succs[i];
  for(int j=0;j<n;++j){
   arc[i][j]={routing::arc[i][j].gain,routing::arc[i][j].risk};
   zV[i][j]=(arc[i][j].bj<<13)+arc[i][j].ct;
  }
 }
 yF=xa::now();bA=std::max(.012,budget-(routing::sec()-start));cM=seed?seed:15076213;
 if(champion.lo>=0)bs(champion.p);
 yy();
 if(!xB&&!yz()&&au.aw<=aB&&sec()<bA-.03){
   if(pr&&yo<=1&&(be||bh||count_if(pre,pre+n,[](auto&v){return v.empty();})*3>=n)){
      chase(min(.92,bA-.016),.089);xG(min(4.24,bA-.060));chase(min(4.28,bA-.020),.089);
   }else chase(bA-.016,.089);
 }
 if(ans.empty())ans=cY;
 auto x=routing::eval(ans);
 if(x.bill<=routing::capB){
   long long den=routing::Q+100000LL*(routing::n-1);
   anchor_points=100.L*(den?(routing::Q+x.arcs.gain)/(long double)den:1.L)*
     expl(-(long double)x.bill/routing::capB-(long double)x.arcs.risk/500000.);
   take(ans);
 }
 mature_seconds=routing::sec()-start;
}
'''+s[b:]
a=s.index(' if(routing::n==1&&routing::Q==0)routing::Q=1;',s.index('int solve(int argc,char**argv){'))
b=s.index(' // Only original feasible complete route may leave the program.',a)
s=s[:a]+''' if(routing::n==1&&routing::Q==0)routing::Q=1;
 double limit=argc>1?min(4.14,atof(argv[1])):4.14;
 uint64_t seed=argc>2?strtoull(argv[2],nullptr,10):15076213;
 bool sterile=argc>3&&string(argv[3])=="sterile";
 int width=-1, anti=broad_certificate();bool proof=false,sparse=false;
 if(!sterile&&anti<5){astra_chain::cover();width=astra_chain::k;}
 if(!sterile&&width>=1&&width<=4&&routing::sec()<.3){
  proof=sparse_pass(min(.52,limit*.25));
  sparse=astra_chain::sparseUsed;
 }
 string mode=proof?"exact":"mature";
 if(!proof){
  double reserve=0;
  if(!sterile&&champion.lo>=0&&sparse)reserve=.72;
  else if(!sterile&&champion.lo>=0&&width>=2&&width<=4)reserve=.94;
  double rest=limit-routing::sec()-reserve-.03;
  if(rest>.12)mature(rest,seed);
#if defined(__GLIBC__)
  if(reserve>0)malloc_trim(0);
#endif
  double after=limit-routing::sec()-.035;
  if(!sterile&&after>.12&&sparse){
   proof=sparse_pass(limit-.04,true);mode=proof?"exact":"sparse-warm";
  }else if(!sterile&&after>.12&&width>=2&&width<=4){
   rolling(limit-.04);mode="rolling-warm";
  }
 }
'''+s[b:]
s=s.replace('<<",\\"width\\":"<<width', '<<",\\"f15_anchor\\":"<<anchor_points<<",\\"f15_seconds\\":"<<mature_seconds<<",\\"antichain_witness\\":"<<anti<<",\\"width\\":"<<width')
s=s.replace('// Astra V14b single-thread, no files or external witness needed.', '// Astra Beacon experimental: gated Tide proofs with a pinned F15 in-process warm solver.',1)
o.write_text(s)
