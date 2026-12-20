// Exact support crossover and gain-lattice certificate.
// Uses the input and comparison primitives of meet.cpp.
#define main demo_meet_main
#include "meet.cpp"
#undef main
namespace hull {
struct Price {I u;int v;}; // T=uX-vJ, H=Kv/u
constexpr I NINF=-(I(1)<<120);
struct Range{
 int mn=INT_MAX,mx=-1,d=0;
 void add(Range s,int x){
   if(mn==INT_MAX){*this=s;mn+=x;mx+=x;return;}
   d=gcd(gcd(d,s.d),abs(s.mn+x-mn));
   mn=min(mn,s.mn+x);mx=max(mx,s.mx+x);
 }
 bool has(int x)const{return mn<=x&&x<=mx&&(!d||(x-mn)%d==0);}
};
struct Choice{int src,job,gain,next;Range parent;};
vector<Choice> net;
struct Val{
 I first=NINF,second=NINF;
 Lab best{};
 Range all,same;
 L fees=0;
 int link=-1;
};
using Map=unordered_map<Key,Val,Hash>;
long long tries=0;int passes=0;
I val(Lab p,Price h){return h.u*(Q+p.x)-I(h.v)*penalty(p);}
void absorb(Val&z,const Val&v,Price h,int i,int j,L more,bool save){
 int x=g[i][j];Lab p{v.best.c+more,v.best.x+x,v.best.t+r[i][j],0};
 I w=val(p,h);
 z.all.add(v.all,x);
 if(w<z.first){z.second=max(z.second,w);return;}
 if(w>z.first){
   z.second=z.first;z.first=w;z.same={};z.link=-1;z.best=p;
 }
 if(v.second!=NINF)z.second=max(z.second,w-v.first+v.second);
 z.same.add(v.same,x);
 if(save){
   if(net.size()>=3000000)throw runtime_error("support memory");
   net.push_back({v.link,j,x,z.link,v.same});z.link=int(net.size())-1;
 }
}
Val run(Price h,bool save=false){
 ++passes;net.clear();
 Map f,y;auto &root=f[{0,n}];root.best={C0,0,0,0};root.first=val(root.best,h);
 root.all=root.same={Q,Q,0};
 for(int t=0;t<n;t++){
   guard();
   U expiry=0;vector<pair<int,U>> ready;
   for(int j=0;j<n;j++)if(lo[j]<=t&&hi[j]>=t){
     U need=0;
     for(int i:pre[j])if(hi[i]>=t)need|=bit[i];
     if(hi[j]==t)expiry|=bit[j];
     ready.emplace_back(j,need);
   }
   for(auto &[key,v]:f)for(auto [j,need]:ready){
     U now=key.m|bit[j];
     if((bit[j]&key.m)||(need&~key.m)||(expiry&~now))continue;
     if((++scalarWork&8191)==0)guard();
     if(y.size()>180000)throw runtime_error("width cap");
     L more=L(a[j])*(sumB-v.fees-b[j]);
     if(v.best.c+more>B)continue;
     auto &z=y[{now&~expiry,j}];
     z.fees=v.fees+b[j];absorb(z,v,h,key.last,j,more,save);
   }
   f.clear();f.swap(y);
 }
 Val sink;
 for(auto &it:f)absorb(sink,it.second,h,it.first.last,n,0,save);
 if(sink.first==NINF)throw runtime_error("no feasible path");
 return sink;
}
unordered_set<U> denied;
bool seek(int e,int target,vector<int>&route){
 if(e==-1)return target==Q;
 U key=(U(e)<<32)|unsigned(target);
 if(denied.count(key))return false;
 for(;e>=0;e=net[e].next){
   if((++tries&4095)==0)guard();
   auto p=net[e];
   if(!p.parent.has(target-p.gain))continue;
   if(seek(p.src,target-p.gain,route)){
      if(p.job!=n)route.push_back(p.job);
      return true;
   }
 }
 if(denied.size()>=500000)throw runtime_error("tie memory");
 denied.insert(key);
 return false;
}
// Exact nearest realizable supported quality on a requested side. The gcd is
// only a bound. Recurse if its rounded neighbor is a hole.
unordered_map<U,int> frontier;
int nearest(int e,int target,bool upper){
 if(e==-1)return (upper?Q>=target:Q<=target)?Q:-1;
 U key=(U(e)<<33)|(U(upper)<<32)|unsigned(target);
 auto it=frontier.find(key);if(it!=frontier.end())return it->second;
 int best=-1;
 for(;e>=0;e=net[e].next){
   if((++tries&4095)==0)guard();
   auto &p=net[e];auto d=p.parent;
   int t=target-p.gain,choice=-1;
   if(upper){
      if(d.mx<t)continue;
      if(d.mn>=t)choice=d.mn;
      else{
         int bound=d.mn+((t-d.mn+d.d-1)/d.d)*d.d;
         if(best!=-1&&bound+p.gain>=best)continue;
         choice=nearest(p.src,t,true);
      }
   }else{
      if(d.mn>t)continue;
      if(d.mx<=t)choice=d.mx;
      else{
         int bound=d.mn+(t-d.mn)/d.d*d.d;
         if(best!=-1&&bound+p.gain<=best)continue;
         choice=nearest(p.src,t,false);
      }
   }
   if(choice==-1)continue;
   choice+=p.gain;
   if(best==-1||(upper?choice<best:choice>best))best=choice;
   if(best==target)break;
 }
 if(frontier.size()>500000)throw runtime_error("nearest cap");
 frontier.emplace(key,best);return best;
}

string digits(I x){
 if(x<0)return "-"+digits(-x);
 string a;do{a.push_back(char('0'+x%10));x/=10;}while(x);
 reverse(a.begin(),a.end());return a;
}
int X(const Lab&p){return Q+p.x;}
struct Result{Price h;int low,high;};
Result price(){
 int h=Q+65000*(n-1);
 Lab p=run({K,h}).best;int z=X(p);
 if(z==h)return {{K,h},h,h};
 Lab q=run({K,z}).best;
 if(X(q)==z)return {{K,z},z,z};
 // If z=0, the second solve uses H=0 and maximizes X.
 // Bracket by the support with X>=H and the one with X<=H.
 if(z<h)swap(p,q); // p is the higher-X support, q the lower.
 for(int k=0;k<48;k++){
   if(X(p)<X(q))throw logic_error("bracket inverted");
   if(X(p)==X(q))return {{K,X(p)},X(p),X(p)};
   I dj=penalty(p)-penalty(q);int dx=X(p)-X(q);
   if(dj<=0)throw logic_error("bad price");
   Price t{dj,dx};
   if(K*dx<dj*X(q))t={K,X(q)};
   else if(K*dx>dj*X(p))t={K,X(p)};
   Lab r=run(t).best;
   I u=val(p,t),v=val(q,t),w=val(r,t);
   if(w<max(u,v))throw logic_error("wrong support");
   auto crit=[&](Lab x){return t.u*X(x)-K*t.v;};
   if(crit(r)==0)return {t,X(r),X(r)};
   if(w==u&&!crit(p))return {t,X(p),X(p)};
   if(w==v&&!crit(q))return {t,X(q),X(q)};
   if(w==u&&w==v)return {t,X(q),X(p)};
   if(crit(r)>0)p=r;else q=r;
 }
 throw runtime_error("price cap");
}
Lab eval(const vector<int>&p){
 if(int(p.size())!=n)throw logic_error("trace");
 bool seen[M]{};Lab w{C0,0,0,0};int last=n;L o=0;
 for(int t=0;t<n;t++){
   int j=p[t];if(seen[j]||t<lo[j]||t>hi[j])throw logic_error("visit");
   for(int v:pre[j])if(!seen[v])throw logic_error("precedence");
   seen[j]=true;w.c+=o*b[j];o+=a[j];w.x+=g[last][j];w.t+=r[last][j];last=j;
 }
 if(w.c>B)throw logic_error("over budget");
 return w;
}
pair<int,int> around(Range s,Price p){
 if(!s.d)return {s.mn,s.mn};
 I h=K*p.v;
 if(I(s.mn)*p.u>h||I(s.mx)*p.u<h)throw logic_error("range");
 int left=s.mn+int((h/p.u-s.mn)/s.d)*s.d;
 int right=left+(left*p.u!=h?s.d:0);
 return {left,right};
}
void solve(){
 read();if(!loose)throw runtime_error("budget not certified redundant");
 auto r=price();Price p=r.h;auto s=run(p,true);
 auto all=around(s.all,p),tie=around(s.same,p);
 Lab best{};vector<int> route;
 map<int,bool> have;
 auto check=[&](int x){
   if(have.count(x))return have.at(x);
   vector<int> q;
   if(!s.same.has(x)||!seek(s.link,x,q))return have[x]=false;
   auto z=eval(q);
   if(val(z,p)!=s.first||X(z)!=x)throw logic_error("wrong label");
   if(route.empty()||compare(z,best)>0)best=z,route=q;
   return have[x]=true;
 };
 bool cross=check(all.first)&&check(all.second);
 bool support=check(tie.first)&&check(tie.second);
 int lower=tie.first,upper=tie.second;
 if(!support){
    lower=nearest(s.link,tie.first,false);upper=nearest(s.link,tie.second,true);
    if(lower<0||upper<0||!check(lower)||!check(upper))throw logic_error("nearest missing");
 }
 if(!check(r.low)||!check(r.high))throw logic_error("missing support");
 for(int i=0;i<n;i++)cout<<route[i]+1<<(i==n-1?'\n':' ');
 cerr<<"K="<<digits(K)<<" u="<<digits(p.u)<<" v="<<p.v<<" x="<<X(best)
   <<" j="<<digits(penalty(best))<<" supportLow="<<r.low<<" supportHigh="<<r.high
   <<" allGCD="<<s.all.d<<" supportGCD="<<s.same.d<<" allNear="<<cross
   <<" tieLow="<<lower<<" tieHigh="<<upper<<" tieNear="<<support<<" tieExact=1"<<" first="<<digits(s.first)
   <<" secondGap="<<(s.second==NINF?"inf":digits(s.first-s.second))
   <<" passes="<<passes<<" transitions="<<scalarWork<<" seek="<<tries
   <<" sec="<<sec()<<"\n";
}
}
int main(int argc,char**argv){
 try{
   ios::sync_with_stdio(false);cin.tie(nullptr);
   if(argc>1)deadline=stod(argv[1]);
   hull::solve();
 }catch(const exception&e){cerr<<"refused "<<e.what()<<'\n';return 2;}
}
