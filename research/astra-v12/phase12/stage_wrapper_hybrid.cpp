// A structurally classified prototype: exact anytime for n<=22 (with same-run
// old-solver insurance); optional tight-cost postprocessing for larger inputs;
// otherwise unchanged mixed baseline. All subprocesses are single CPU.
// POSIX harness prototype, not a direct contest single-file submission.
#define main astra_stage_regular_main
#include "stage_wrapper.cpp"
#undef main
int main(int argc,char**argv){
 try{
   ios::sync_with_stdio(false);cin.tie(nullptr);
   if(argc<8){cerr<<"usage: stage_wrapper_hybrid auto LIMIT SEED POLICY SMALL_EXEC OPT_EXEC FIRST_BUDGET\n";return 2;}
   double lim=min(4.12,atof(argv[2])),first=atof(argv[7]);string seed=argv[3],policy=argv[4];
   string smallExe=filesystem::absolute(argv[5]).string(),optExe=filesystem::absolute(argv[6]).string();
   if(policy!="small-only"&&policy!="tight-blockdp"&&policy!="all-blockdp")return 2;
   char self[4096];ssize_t k=readlink("/proc/self/exe",self,sizeof(self)-1);if(k<0)return 2;self[k]=0;
   string folder=filesystem::path(self).parent_path().string();
   string data((istreambuf_iterator<char>(cin)),istreambuf_iterator<char>());In reader{data};int n=reader.get();
   if(n<1||n>500)return 2;
   TempDir temp;auto path=[&](string name){return (temp.dir/name).string();};
   string input=path("i"),cls=path("class"),clsErr=path("class.err"),baseOut=path("base.out"),baseErr=path("base.err"),optOut=path("opt.out"),optErr=path("opt.err");
   {ofstream f(input,ios::binary);f.write(data.data(),data.size());}
   Child clsStat=child({folder+"/classify"},input,cls,clsErr,min(.65,lim-.12));
   string branch="v10repo";if(clsStat.status==0){ifstream f(cls);f>>branch;}
   const set<string> allowed={"flat","free","lattice","tight","v10repo"};
   if(!allowed.count(branch))branch="v10repo";
   bool optimize=n<=22||policy=="all-blockdp"||(policy=="tight-blockdp"&&branch=="tight");
   if(!optimize){
      // Replace the wrapper process with the original solver; no extra
      // parent memory or postprocessing, and all prior wall time is charged.
      double remaining=max(.01,lim-sec()-.010);
      int fd=open(input.c_str(),O_RDONLY);if(fd<0)return 2;
      if(dup2(fd,STDIN_FILENO)<0)return 2;close(fd);
      error_code e;filesystem::remove_all(temp.dir,e);
      cerr<<"hybrid policy="<<policy<<" branch="<<branch<<" direct=true class_wall="<<clsStat.elapsed<<" overhead="<<sec()<<"\n";
      vector<string>args={folder+"/"+branch,"auto",num(remaining),seed,"2.35"};
      vector<char*>av;for(auto&s:args)av.push_back(s.data());av.push_back(nullptr);execv(av[0],av.data());return 127;
   }
   Eval e(data);data.clear();data.shrink_to_fit();
   double target=n<=22?.25:first;
   // For small n the historical exact/heuristic output is cheap insurance.
   // The main new exact Pareto solver obtains the rest of the time.
   Child base=child({folder+"/"+branch,"auto",num(max(.01,target-sec()-.012)),seed,"2.35"},input,baseOut,baseErr,min(lim-.12,target+.18));
   pair<double,vector<int>>best={-1,{}};if(base.status==0)best=e.eval(baseOut);double initial=best.first;
   double rem=lim-sec()-.10;Child second;
   if(rem>.045){
      vector<string>args;
      if(n<=22)args={smallExe,"envelope",num(rem),"550000","200000"};
      else args={optExe,"auto",num(rem),seed,best.first>=0?baseOut:"-","0"};
      second=child(args,input,optOut,optErr,lim-.035);
      if(second.status==0){auto v=e.eval(optOut);if(v.first>best.first)best=move(v);}
   }
   if(best.first>=0)for(int i=0;i<n;i++)cout<<best.second[i]+1<<(i+1==n?'\n':' ');
   cerr<<fixed<<setprecision(12)<<"stage_wrapper branch="<<(n<=22?"pareto_anytime":branch)<<" seedscore="<<initial<<" final="<<best.first<<" wall="<<sec()<<"\n";
   printChild("classifier",clsStat,clsErr);printChild("first",base,baseErr);printChild("second",second,optErr);
   return best.first<0?3:0;
 }catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}
