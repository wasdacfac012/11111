// POSIX development/formal benchmark harness for a one-CPU sequential
// composition. No previous-run seed, no external solution, no input IDs.
// All stage programs must be frozen together. This is not a Codeforces
// single-file submission: eventual integration of chosen stages is separate.
#include <bits/stdc++.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <signal.h>
#include <unistd.h>
using namespace std;
using I=long long;using Clock=chrono::steady_clock;
auto beginTime=Clock::now();
double sec(){return chrono::duration<double>(Clock::now()-beginTime).count();}
struct TempDir{
  filesystem::path dir;
  TempDir(){char tmp[]="/tmp/astra_stage_XXXXXX";char*p=mkdtemp(tmp);if(!p)throw runtime_error("mkdtemp");dir=p;}
  ~TempDir(){error_code e;filesystem::remove_all(dir,e);}
};
string num(double x){ostringstream s;s<<fixed<<setprecision(6)<<x;return s.str();}
struct Child{int status=-1; double elapsed=0,cpu=0;long rss=0;bool killed=false;};
Child child(const vector<string>&args,const string&inp,const string&out,const string&err,double until){
 Child z;double t=sec();pid_t pid=fork();
 if(pid<0)return z;
 if(!pid){
    // Parent has a small input copy; reserve a conservative 16MiB margin
    // against total process-tree memory. No child starts a detached group.
    rlimit m{240ULL*1024*1024,240ULL*1024*1024};setrlimit(RLIMIT_AS,&m);
    int a=open(inp.c_str(),O_RDONLY),b=open(out.c_str(),O_WRONLY|O_CREAT|O_TRUNC,0600),c=open(err.c_str(),O_WRONLY|O_CREAT|O_TRUNC,0600);
    if(a<0||b<0||c<0)_exit(121);dup2(a,STDIN_FILENO);dup2(b,STDOUT_FILENO);dup2(c,STDERR_FILENO);close(a);close(b);close(c);
    vector<char*>argv;for(auto&s:args)argv.push_back(const_cast<char*>(s.c_str()));argv.push_back(nullptr);
    execv(argv[0],argv.data());_exit(127);
 }
 int raw=0;rusage use{};
 while(true){
   pid_t got=wait4(pid,&raw,WNOHANG,&use);if(got==pid)break;
   if(got<0){if(errno==EINTR)continue;z.status=-2;return z;}
   if(sec()>=until){kill(pid,SIGKILL);while(wait4(pid,&raw,0,&use)<0&&errno==EINTR){}z.killed=true;break;}
   usleep(1500);
 }
 z.status=WIFEXITED(raw)?WEXITSTATUS(raw):WIFSIGNALED(raw)?-WTERMSIG(raw):-3;
 z.elapsed=sec()-t;z.cpu=use.ru_utime.tv_sec+1e-6*use.ru_utime.tv_usec+use.ru_stime.tv_sec+1e-6*use.ru_stime.tv_usec;z.rss=use.ru_maxrss;
 return z;
}
struct In{
 const string&s;size_t p=0;
 I get(bool milli=false){
   while(p<s.size()&&(unsigned char)s[p]<=' ')++p;
   if(p==s.size())throw runtime_error("input EOF");
   I x=0;bool seen=false;while(p<s.size()&&s[p]>='0'&&s[p]<='9'){x=x*10+s[p++]-'0';seen=true;}
   if(milli){x*=1000;int by=100;if(p<s.size()&&s[p]=='.'){++p;while(p<s.size()&&s[p]>='0'&&s[p]<='9'){if(!by)throw runtime_error("precision");x+=by*(s[p++]-'0');by/=10;seen=true;}}}
   if(!seen||(p<s.size()&&(unsigned char)s[p]>' '))throw runtime_error("format");return x;
 }
};
struct Eval{
 int n,Q=0;I B,C0=0;vector<I>o,p;vector<int>G,R,lo,hi;vector<pair<int,int>>e;
 Eval(const string& s){In a{s};n=a.get();I initial=a.get();B=a.get();if(n<1||n>500||B<1)throw runtime_error("range");
    o.resize(n);p.resize(n);for(int i=0;i<n;i++){Q+=a.get(true);o[i]=a.get();p[i]=a.get();I f=a.get();C0+=o[i]*f+initial*p[i];}
    G.resize(n*n);R.resize(n*n);for(int&x:G)x=a.get(true);for(int&x:R)x=a.get(true);
    int m=a.get();for(int i=0;i<m;i++){int x=a.get()-1,y=a.get()-1;e.push_back({x,y});}
    lo.resize(n);hi.resize(n);for(int i=0;i<n;i++){lo[i]=a.get()-1;hi[i]=a.get()-1;}
 }
 pair<double,vector<int>> eval(const string&path){
    ifstream f(path);vector<int>v,pos(n,-1);
    for(int t=0;t<n;t++){
       string s;if(!(f>>s)||s.empty()||s.size()>10||!all_of(s.begin(),s.end(),[](unsigned char c){return isdigit(c);}))return {-1,{}};
       I x=stoll(s)-1;if(x<0||x>=n||pos[x]>=0||t<lo[x]||t>hi[x])return {-1,{}};pos[x]=t;v.push_back(x);
    }
    string extra;if(f>>extra)return {-1,{}};
    for(auto [a,b]:e)if(pos[a]>=pos[b])return {-1,{}};
    I C=C0,s=0;int g=0,r=0;
    for(int t=0;t<n;t++){int i=v[t];C+=s*p[i];s+=o[i];if(t){g+=G[v[t-1]*n+i];r+=R[v[t-1]*n+i];}}
    if(C>B)return {-1,{}};
    I den=Q+100000LL*(n-1);
    double score=100.*(den?double(Q+g)/den:1.)*exp(-double(C)/B-r/500000.);
    return {score,v};
 }
};
void printChild(const char* stage,Child z,const string&err){
 cerr<<stage<<" ret="<<z.status<<" killed="<<z.killed<<" wall="<<z.elapsed<<" cpu="<<z.cpu<<" rss="<<z.rss;
 ifstream log(err);string line,last;while(getline(log,line))if(!line.empty())last=line;
 if(last.size()>800)last=last.substr(0,800);
 if(!last.empty())cerr<<" lastlog=["<<last<<"]";cerr<<"\n";
}
int main(int argc,char**argv){
 try{
   ios::sync_with_stdio(false);cin.tie(nullptr);
   if(argc<7){cerr<<"Usage: stage_wrapper auto LIMIT SEED FIRST_BUDGET OPTIMIZER STYLE [MODE]\n";return 2;}
   double lim=min(4.12,atof(argv[2])),first=atof(argv[4]);string seed=argv[3];
   string opt=filesystem::absolute(argv[5]).string(),style=argv[6],mode=argc>7?argv[7]:"0";
   if(lim<=.15||first<=.05||first>=lim-.12)return 2;
   char self[4096];ssize_t k=readlink("/proc/self/exe",self,sizeof(self)-1);if(k<0)return 2;self[k]=0;
   string folder=filesystem::path(self).parent_path().string();
   string data((istreambuf_iterator<char>(cin)),istreambuf_iterator<char>());Eval e(data);
   TempDir temp;auto path=[&](string name){return (temp.dir/name).string();};
   string input=path("instance.in"),cls=path("class"),clsErr=path("class.err"),baseOut=path("base.out"),baseErr=path("base.err"),optOut=path("opt.out"),optErr=path("opt.err");
   {ofstream f(input,ios::binary);f.write(data.data(),data.size());}data.clear();data.shrink_to_fit();
   Child clsStat=child({folder+"/classify"},input,cls,clsErr,min(first-.02,.65));
   string branch="v10repo";if(clsStat.status==0){ifstream f(cls);f>>branch;}
   const set<string> allowed={"flat","free","lattice","tight","v10repo"};
   if(!allowed.count(branch))branch="v10repo";
   double baseLimit=max(.01,first-sec()-.012);
   Child base=child({folder+"/"+branch,"auto",num(baseLimit),seed,"2.35"},input,baseOut,baseErr,min(lim-.12,first+.18));
   pair<double,vector<int>> best={-1,{}};if(base.status==0)best=e.eval(baseOut);
   double initial=best.first;
   double rem=lim-sec()-.10;
   Child second;
   if(rem>.045){
      vector<string>args={opt};
      if(style=="blockdp"){args.push_back("auto");args.push_back(num(rem));args.push_back(seed);args.push_back(best.first>=0?baseOut:"-");args.push_back(mode);}
      else if(style=="seedplain"){args.push_back(num(rem));args.push_back(seed);if(best.first>=0)args.push_back(baseOut);}
      else if(style=="plain"){args.push_back(num(rem));args.push_back(seed);}
      else if(style=="plain-auto"){args.push_back("auto");args.push_back(num(rem));args.push_back(seed);}
      else return 2;
      second=child(args,input,optOut,optErr,lim-.035);
      if(second.status==0){auto v=e.eval(optOut);if(v.first>best.first)best=move(v);}
   }
   if(best.first>=0){for(int i=0;i<e.n;i++)cout<<best.second[i]+1<<(i+1==e.n?'\n':' ');}
   cerr<<fixed<<setprecision(12)<<"stage_wrapper branch="<<branch<<" seedscore="<<initial<<" final="<<best.first<<" wall="<<sec()<<"\n";
   printChild("classifier",clsStat,clsErr);printChild("first",base,baseErr);printChild("second",second,optErr);
   return best.first<0?3:0;
 }catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}
