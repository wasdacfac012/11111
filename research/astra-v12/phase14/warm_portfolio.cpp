// Sequential single-CPU V14 portfolio prototype.
// All candidate paths generated during this run. No test IDs or stored answers.
// POSIX subprocess isolation; not yet a monolithic contest submission.
#define main old_stage_main
#include "../phase12/stage_wrapper.cpp"
#undef main
#define main joint_main_unused
#include "../old/AstraJoint.cpp"
#undef main
#include "../phase12/pareto_envelope.hpp"

namespace warmth {
using Z=astra_pareto::I;
using Seq=vector<int>;
struct Entry {
 Seq p;
 routing::Sol sol;
 Z lo=-1,hi=-1;
 double displayed=-1;
 bool valid()const{return lo>=0;}
};
Entry read_route(const string& path){
 using namespace routing;
 ifstream f(path);Entry v;v.p.resize(n);
 for(int&i:v.p){string tok;if(!(f>>tok)||tok.empty()||tok.size()>10||!all_of(tok.begin(),tok.end(),[](unsigned char c){return isdigit(c);}))return {};
   long long x=stoll(tok);if(x<1||x>n)return {};i=int(x-1);}
 string extra;if(f>>extra)return {};
 v.sol=eval(v.p);if(v.sol.bill>capB)return {};
 auto interval=astra_pareto::exp_interval(v.sol.bill,v.sol.arcs.risk,capB);
 long long x=Q+v.sol.arcs.gain,den=Q+100000LL*(n-1);
 if(den==0)x=den=1;
 v.lo=Z(x)*interval.lo;v.hi=Z(x)*interval.hi;
 v.displayed=100.L*x/den*expl(-(long double)v.sol.bill/capB-(long double)v.sol.arcs.risk/500000.);
 return v;
}
void emit(const Entry&e,ostream&out){
 if(!e.valid())return;
 for(int i=0;i<(int)e.p.size();++i)out<<e.p[i]+1<<(i+1==(int)e.p.size()?'\n':' ');
}
bool offer(Entry&best,const Entry&v,bool exact=false){
 if(!v.valid())return false;
 // Strict acceptance: certified disjoint interval only, or trusted model
 // proof of optimal route, which must not contradict prior strict witness.
 if(!best.valid()||v.lo>best.hi||(exact&&v.hi>=best.lo)){best=v;return true;}
 return false;
}
string read_file(const string&p){ifstream f(p);return string((istreambuf_iterator<char>(f)),istreambuf_iterator<char>());}
bool json_true(const string&s,const char*k){return s.find(string("\"")+k+"\":true")!=string::npos;}
double json_double(const string&s,const char*k,double def){auto pos=s.find(string("\"")+k+"\":");return pos==string::npos?def:atof(s.c_str()+pos+strlen(k)+3);}
int solve(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 double lim=argc>2?min(4.12,atof(argv[2])):4.12;
 const string seed=argc>3?argv[3]:"15076213";
 // Default paths relative to this executable, not working directory.
 char exe[4096];ssize_t el=readlink("/proc/self/exe",exe,sizeof(exe)-1);if(el<0)return 2;exe[el]=0;
 auto self=filesystem::path(exe).parent_path().string();
 string ref=filesystem::absolute(filesystem::path(self)/"../../phase13/bin").lexically_normal().string();
 string roller=argc>4?filesystem::absolute(argv[4]).string():self+"/warm_rolling_frozen";
 const bool rollEnabled=filesystem::is_regular_file(roller)&&access(roller.c_str(),X_OK)==0;
 if(lim<.2)return 2;
 TempDir temp;
 auto path=[&](const char*name){return(temp.dir/name).string();};
 string input=path("input"),classOut=path("class"),classErr=path("class.err");
 string probeOut=path("probe.out"),probeErr=path("probe.err"),baseOut=path("base.out"),baseErr=path("base.err");
 string snap=path("snapshot"),inc=path("inc"),lastOut=path("last.out"),lastErr=path("last.err");
 {ofstream f(input,ios::binary);f<<cin.rdbuf();if(!f)return 2;}
 auto cls=child({ref+"/classify"},input,classOut,classErr,min(.65,lim-.15));
 string branch="v10repo";double span=1,ratio=0;int chains=501,longest=0,active=501;
 if(cls.status==0){ifstream f(classOut);f>>branch>>span>>chains>>longest>>ratio>>active;}
 if(!set<string>{"v10repo","flat","lattice","tight","free"}.count(branch))branch="v10repo";
 bool narrow=chains<=16;
 // The general-width mode makes no claims or comparisons. Replace this
 // process by the appropriate mature branch with the remaining budget,
 // avoiding artificial kills and duplicated parsing. A mechanical C++17
 // port of the repository V10 uses the same deterministic input/RNG.
 if(!narrow){
   int fd=open(input.c_str(),O_RDONLY);
   if(fd<0||dup2(fd,STDIN_FILENO)<0)return 2;
   close(fd);
   error_code ec;filesystem::remove_all(temp.dir,ec);
   double remaining=max(.02,lim-sec()-.008);
   string baseExe=branch=="v10repo"?self+"/warm_v10_frozen":ref+"/"+branch;
   vector<string>args={baseExe,"auto",num(remaining),seed};
   if(branch!="v10repo")args.push_back("2.35");
   cerr<<"warm_portfolio branch="<<branch<<" mode=mature-only chains="<<chains<<" graph_ready=0 global_exact=0 overhead="<<sec()<<"\n";
   cerr<<"{\"proof\":\"PORTFOLIO_INCUMBENT\",\"global_exact\":false,\"score_lo\":0,\"score_upper\":100,\"mode\":\"mature-only\",\"chains\":"<<chains<<",\"graph_ready\":false}\n";
   vector<char*>av;for(auto& x:args)av.push_back(x.data());av.push_back(nullptr);
   execv(av[0],av.data());return 127;
 }
 // Input parser independent of all narrow-candidate subprocesses.
 if(!freopen(input.c_str(),"rb",stdin))return 2;
 routing::AstraTextReader reader;
 if(!reader.load()||!reader.finish())return 2;
 // Structural gate only; classifier counts a valid direct-edge chain cover,
 // which can overestimate true poset width. Unsupported cases retain mature.
 Entry best;
 Child probe,base,last;
 bool graph=false,proof=false;
 string mode=narrow?"sparse-probe":"mature-only";
 double probeUpper=100,probeScore=-1,matureScore=-1,finalUpper=100;
 auto store=[&](){ofstream f(inc);emit(best,f);};
 if(narrow&&sec()+.3<lim){
   double deadline=min(lim*.22,.55);
   double rem=deadline-sec()-.02;
   if(rem>.05){
     probe=child({self+"/warm_chain_probe_frozen",num(rem),"-"},input,probeOut,probeErr,deadline+.05);
     string s=read_file(probeErr);
     if(probe.status==0){
       Entry v=read_route(probeOut);
       proof=json_true(s,"global_exact")&&v.valid();
       offer(best,v,proof);
       probeScore=v.displayed;
       graph=json_true(s,"graph_ready");
       probeUpper=json_double(s,"score_upper",100.);
       finalUpper=probeUpper;
     }
   }
 }
 if(!proof){
   // Complete sparse graph but no proof: invest a final warm exact pass.
   // Large graph: give mature search priority. If rolling available, reserve
   // a single global scalar pass for width 2..4 only (never claim exact).
   double reserve=0;
   if(best.valid()&&graph)reserve=.75;
   else if(best.valid()&&narrow&&chains>=2&&chains<=4&&rollEnabled)reserve=1.05;
   double deadline=lim-reserve-.065;
   if(sec()+.06<deadline){
     vector<string>args;
     if(narrow&&branch=="v10repo"){
       if(best.valid())store();
       args={self+"/warm_v10_frozen","auto",num(max(.02,deadline-sec()-.025)),seed,snap,best.valid()?inc:"-"};
     }else args={ref+"/"+branch,"auto",num(max(.02,deadline-sec()-.025)),seed,"2.35"};
     base=child(args,input,baseOut,baseErr,deadline+.045);
     auto v=read_route(baseOut),w=read_route(snap);
     matureScore=max(v.displayed,w.displayed);
     offer(best,v);offer(best,w);
   }
   double remain=lim-sec()-.08;
   if(graph&&remain>.12){
      if(best.valid())store();
      last=child({self+"/warm_chain_probe_frozen",num(remain),best.valid()?inc:"-"},input,lastOut,lastErr,lim-.025);
      auto v=read_route(lastOut);
      string s=read_file(lastErr);
      bool exact=last.status==0&&v.valid()&&json_true(s,"global_exact")&&(!best.valid()||v.hi>=best.lo);
      offer(best,v,exact);proof=exact;
      if(last.status==0)finalUpper=min(finalUpper,json_double(s,"score_upper",100.));
      mode="sparse-warm";
   }else if(narrow&&chains>=2&&chains<=4&&rollEnabled&&remain>.12){
      if(best.valid())store();
      last=child({roller,num(remain),best.valid()?inc:"-"},input,lastOut,lastErr,lim-.025);
      auto v=read_route(lastOut);offer(best,v);
      if(last.status==0)finalUpper=min(finalUpper,json_double(read_file(lastErr),"score_upper",100.));
      mode="rolling-warm";
   }else if(narrow)mode="mature-fallback";
 }
 // Child score summaries are printed as rounded decimal. Move them
 // outward before reporting the combined numeric interval; original raw
 // certificates remain in stderr. A conflict is reported, never hidden.
 bool conflict=best.valid()&&finalUpper+1e-8<best.displayed;
 if(conflict){proof=false;mode="bound-conflict";finalUpper=100;}
 if(proof)mode="exact";
 double safeUpper=min(100.,finalUpper+1e-9);
 long long den=routing::Q+100000LL*(routing::n-1);if(den==0)den=1;
 long double lower=best.valid()?(long double)(best.lo*Z(1000000000000LL)/(Z(astra_pareto::P)*den))/10000000000.L:0;
 emit(best,cout);
 cerr<<fixed<<setprecision(12)<<"warm_portfolio branch="<<branch
     <<" mode="<<mode<<" chains="<<chains<<" span="<<span<<" graph_ready="<<graph
     <<" global_exact="<<proof<<" probe_score="<<probeScore<<" probe_upper="<<probeUpper
     <<" mature_score="<<matureScore<<" final="<<best.displayed<<" score_upper="<<safeUpper<<" wall="<<sec()<<"\n";
 printChild("classifier",cls,classErr);printChild("probe",probe,probeErr);
 printChild("first",base,baseErr);printChild("second",last,lastErr);
 if(probe.status==0)cerr<<"probe_certificate "<<read_file(probeErr);
 if(last.status==0)cerr<<"last_certificate "<<read_file(lastErr);
 cerr<<setprecision(12)<<"{\"proof\":\""<<(proof?"GLOBAL_OPTIMUM":"PORTFOLIO_INCUMBENT")
     <<"\",\"global_exact\":"<<(proof?"true":"false")<<",\"score_lo\":"<<lower<<",\"score_upper\":"<<safeUpper
     <<",\"mode\":\""<<mode<<"\",\"chains\":"<<chains<<",\"graph_ready\":"<<(graph?"true":"false")
     <<",\"bound_conflict\":"<<(conflict?"true":"false")<<"}\n";
 return best.valid()?0:3;
}
}
int main(int argc,char**argv){try{return warmth::solve(argc,argv);}catch(const exception&e){cerr<<e.what()<<"\n";return 4;}}
