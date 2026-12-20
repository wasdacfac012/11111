// Single-threaded diagnostic. No recipe, no identifier and no saved path in the program.
// Uses the repository's input, assignment and integer exponential enclosure.
#define main archive_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
namespace timed {
using namespace routing;
using exact::ensure;
struct E {int i,j,cut; double w,x; int id;};
using Mask=bitset<Max>;
struct Separator {
 int u,v,s,e,loc;
 vector<Mask> S;
 Mask ok;
 vector<int> payment;
 double value;
};

struct Cdf{int i,j,s;};
struct Best{
 L top=-inf,second=-inf;int from=-1;
 inline void add(L v,int i){if(v>top){second=top;top=v;from=i;}else if(v>second)second=v;}
 inline L except(int i)const{return from==i?second:top;}
};


struct Dinic {
 struct Edge{int to;double c;};
 vector<Edge> e;
 vector<vector<int>>g;
 vector<int>level,cur;
 Dinic(int k):g(k),level(k),cur(k){}
 void add(int i,int j,double c){
    if(i==j||c<=1e-10)return;
    g[i].push_back(e.size());e.push_back({j,c});
    g[j].push_back(e.size());e.push_back({i,0});
 }
 bool bfs(){
    fill(level.begin(),level.end(),-1);vector<int>q(1,0);level[0]=0;
    for(int p=0;p<int(q.size());p++){
      int u=q[p];for(int id:g[u])if(e[id].c>1e-10&&level[e[id].to]<0){
         level[e[id].to]=level[u]+1;q.push_back(e[id].to);
      }
    }
    return level[1]>=0;
 }
 double dfs(int i,double d){
    if(i==1)return d;
    for(int &p=cur[i];p<int(g[i].size());++p){
       int id=g[i][p];auto&a=e[id];if(a.c<1e-10||level[i]+1!=level[a.to])continue;
       double w=dfs(a.to,min(a.c,d));
       if(w>1e-10){a.c-=w;e[id^1].c+=w;return w;}
    }
    return 0;
 }
 void go(){while(bfs()){fill(cur.begin(),cur.end(),0);while(dfs(0,1e30)>1e-10){}}}
};
struct Gate {
  int u,loc;
  Mask late,early;
  vector<Mask> T;
  vector<int> positive,negative;
};
struct Flow {
 vector<Gate> gates;
 vector<int> maypay[Max];
 long long memory=0;


 int H,k,dim,baseDim,edgeN=0;
 vector<Separator> pieces;
 vector<pair<int,int>> affected[Max];
 VD marked,edgeUse;
 vector<int> idx[Max][Max];
 long long payments=0;
 set<tuple<int,int,int,int>> history;

 L root,bill,base,record,witness;
 L w[Max][Max];bool allowed[Max][Max]{};
 vector<Cdf> cuts;vector<vector<int>> at;int offset[Max][Max];
 vector<pair<int,int>> cand;
 vector<vector<E>> pairs;
 vector<int> active[Max];
 VD x;
 double b[Max][Max],F[Max][Max],C[Max][Max],P[Max][Max],Hstar[Max][Max];
 double q[Max][Max],tempo;
 Seq ref;
 void build(const char*fname,int keep,int stride){
   ensure(n>=2&&flat,"only equal-ratio n>=2");
   ref.resize(n); ifstream fi(fname);for(int&i:ref){ensure(bool(fi>>i)&&i>=1&&i<=n,"bad witness");--i;}
   auto y=eval(ref);ensure(y.bill<=capB,"infeasible"); H=Q+y.arcs.gain;ensure(H>=10000,"H too small");
   bill=downward(Z(T)*y.bill,capB);
   witness=downward(Z(T)*y.arcs.gain,H)-20000LL*y.arcs.risk;
   auto ap=make_unique<Match>(n+1);
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
     if(i==j)continue;
     if(i==n){if(Lo[j]>0)continue;}
     else if(j==n){if(Hi[i]!=n-1)continue;}
     else if(preds[i][j]||(succs[i]&preds[j]).any()||Lo[i]+1>Hi[j]||Lo[j]>Hi[i]+1)continue;
     ap->w[i][j]=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk;
   }
   ap->solve();base=ap->score;record=base;
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      allowed[i][j]=ap->w[i][j]!=-inf;
      w[i][j]=allowed[i][j]?ap->w[i][j]+ap->u[i]+ap->v[j]:-inf;ensure(w[i][j]<=0,"reduced");
   }
   dim=n;at.resize(n);
   for(int i=0;i<n;i++)for(int j:post[i]){
     for(int s=max(0,Lo[j]-1);s<=min(n-2,Hi[i]);s+=stride){
      at[s+1].push_back(dim);cuts.push_back({i,j,s});dim++;
    }
   }
   k=keep;
   x.assign(dim,0);for(int c=n;c<dim;c++)x[c]=.085;
   for(int t=0;t<n;t++)for(int i=0;i<n;i++)if(Lo[i]<=t&&Hi[i]>=t)active[t].push_back(i);
   set<pair<int,int>> st;
   for(int i=0;i<n;i++){
      for(int rev=0;rev<2;rev++){
        vector<pair<L,int>> a;
        for(int j=0;j<n;j++)if(rev?allowed[j][i]:allowed[i][j])a.emplace_back(-(rev?w[j][i]:w[i][j]),j);
        sort(a.begin(),a.end());int cnt=0;
        for(auto [d,j]:a){ if(cnt++>=k)break;st.insert(rev?make_pair(j,i):make_pair(i,j));}
      }
   }
   for(auto [i,j,s]:cuts)if(allowed[i][j])st.insert({i,j});
   for(int t=1;t<n;t++)st.insert({ref[t-1],ref[t]});
   cand.assign(st.begin(),st.end());
   pairs.resize(n);
   for(auto [i,j]:cand)for(int t=max(Lo[i]+1,Lo[j]);t<=min(Hi[i]+1,Hi[j]);t++)pairs[t].push_back({i,j,0,0});
   for(int t=1;t<n;t++){
     for(int m:at[t]){auto [i,j,s]=cuts[m-n];offset[i][j]=m;}
     for(auto&e:pairs[t])e.cut=offset[e.i][e.j];
     for(int m:at[t]){auto [i,j,s]=cuts[m-n];offset[i][j]=0;}
   }
   baseDim=dim;
   for(int t=1;t<n;t++)for(auto&e:pairs[t]){
      idx[t][e.i].push_back(int(&e-&pairs[t][0]));
      e.id=edgeN++;
   }
   marked.assign(edgeN,0.);edgeUse.assign(edgeN,0.);
   cerr<<"variables "<<dim<<" active arcs "<<cand.size()<<" layers "<<n<<" build "<<sec()<<'\n';
 }
 // Integer certificate. Lambda_s*(1[a<s] - 1[b<=s+1] + 1[a=s and b=s+1])>=0 for each precedence a<b.

 inline void adjust(int t,const VD&y,int sign){

   for(int idx:maypay[t]){
     auto &a=gates[idx];
     L l=sign*llround(Scale*min(10.,y[a.loc]*y[a.loc]));
     auto&old=a.T[t-1];auto&now=a.T[t];
     for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
        for(int j:active[t])if(!a.early[j]&&!now[j])w[i][j]+=l;
     }
     for(auto i=a.late._Find_first();i<Max;i=a.late._Find_next(i)){
        for(auto j=now._Find_first();j<Max;j=now._Find_next(j))w[i][j]-=l;
     }
   }
   for(auto [m,z]:affected[t]){
      auto &a=pieces[m]; L l=sign*llround(Scale*min(10.,y[a.loc]*y[a.loc]));
      for(auto i=a.S[z]._Find_first();i<Max;i=a.S[z]._Find_next(i)){
        for(int j:active[t])if(a.ok[j]&&!a.S[z+1][j])w[i][j]+=l;
      }
   }
 }
 // The reachability cut can use any support threshold. Certification always uses all arcs.
 void addcuts(int limit, int d, int stride,double theta,int turn){
    VD g;objective(x,g);
    vector<Separator> all;
    for(int u=0;u<n;u++)for(int v:post[u]){
       Mask ok=~(preds[u]|succs[v]);ok.reset(u);ok.set(v);
       vector<pair<int,int>> targets;
       for(int start=max(0,Lo[v]-d)+turn%stride;start<=min(n-2,Hi[u]);start+=stride){
          int en=min(Hi[v],start+d);
          if(en<=start||history.count({u,v,start,en}))continue;
          double gap=Hstar[en][v]-(start?Hstar[start-1][u]:0.);
          if(gap<=.004)continue;
          Separator a{u,v,start,en,-1,{},ok,{},0};a.S.resize(en-start+1);
          for(int t=start;t<=en;t++){
             if(Lo[u]<=t&&t<=Hi[u])a.S[t-start].set(u);
             if(t==start)continue;
             auto&old=a.S[t-start-1],&now=a.S[t-start];
             for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
               for(int r:idx[t][i]){
                  auto&e=pairs[t][r];
                  if(e.x>theta&&e.j!=v&&ok[e.j])now.set(e.j);
               }
             }
             for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
               for(int r:idx[t][i]){
                  auto&e=pairs[t][r];if(ok[e.j]&&!now[e.j])gap-=e.x;
               }
             }
             if(gap<=.004)break;
          }
          if(gap>.004){a.value=gap;all.push_back(move(a));}
       }
    }
    sort(all.begin(),all.end(),[](auto&a,auto&b){return a.value>b.value;});
    long long old=payments;int entered=0;
    for(auto&a:all){
       if(entered>=limit||payments>7500000)break;
       for(int t=a.s+1;t<=a.e;t++){
          auto &old=a.S[t-a.s-1],&now=a.S[t-a.s];
          for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
             for(int r:idx[t][i]){
                auto&e=pairs[t][r];if(a.ok[e.j]&&!now[e.j])a.payment.push_back(e.id);
             }
          }
          affected[t].push_back({int(pieces.size()),t-a.s-1});
       }
       a.loc=dim++;x.push_back(.036);payments+=a.payment.size();++entered;
       history.insert({a.u,a.v,a.s,a.e});
       pieces.push_back(move(a));
    }
    cerr<<"cuts "<<entered<<" of "<<all.size()<<" payments "<<payments-old<<" gap "<<(all.empty()?0:all[0].value)<<" t "<<sec()<<'\n';
 }

 void noreturn(double frac){
    VD g;objective(x,g);
    vector<vector<vector<int>>> positive(n,vector<vector<int>>(n));
    for(int t=1;t<n;t++)for(auto&e:pairs[t])if(e.x>1e-4)positive[t][e.i].push_back(int(&e-&pairs[t][0]));
    int kept=0;double worst=0;long long inc=0;
    for(int u=0;u<n;u++){
       Gate g;g.u=u;g.late=succs[u];g.late.set(u);g.early=preds[u];g.early.set(u);g.T.resize(n);
       for(int t=Hi[u];t>0;t--){
           auto&nxt=g.T[t];auto&cur=g.T[t-1];
           for(int i:active[t-1])if(!g.late[i]&&!g.early[i]&&P[t-1][i]>3e-4){
              double d=0;
              for(int r:positive[t][i]){
                 auto&e=pairs[t][r];if(g.early[e.j]||nxt[e.j])d+=e.x;
              }
              if(d>frac*P[t-1][i])cur.set(i);
           }
       }
       // Keep only reachable states in the negative part of the cut.
       double gap=0;
       g.T[0].reset();
       for(int t=1;t<n;t++){
          Mask from=g.T[t-1]|g.late;if(g.T[t].none()&&g.T[t-1].none())continue;
          Mask reach;
          for(auto i=from._Find_first();i<Max;i=from._Find_next(i)){
             for(int r:positive[t][i])reach.set(pairs[t][r].j);
          }
          g.T[t]&=reach;
       }
       static int num[Max][Max];int nodes=2;
       for(int t=1;t<n;t++)for(auto i=g.T[t]._Find_first();i<Max;i=g.T[t]._Find_next(i))num[t][i]=nodes++;
       if(nodes==2)continue;
       Dinic graph(nodes);
       for(int t=1;t<n;t++){
          auto &old=g.T[t-1],&now=g.T[t];Mask from=old|g.late;
          if(old.none()&&now.none())continue;
          for(auto i=from._Find_first();i<Max;i=from._Find_next(i)){
             int z=old[i]?num[t-1][i]:0;
             double end=0;
             for(int r:positive[t][i]){
                auto&e=pairs[t][r];
                if(now[e.j])graph.add(z,num[t][e.j],e.x);
                else if(z&&!g.early[e.j])end+=e.x;
             }
             if(end>0)graph.add(z,1,end);
          }
       }
       graph.go();
       for(int t=1;t<n;t++)for(auto i=g.T[t]._Find_first();i<Max;i=g.T[t]._Find_next(i))
          if(graph.level[num[t][i]]<0)g.T[t].reset(i);
       for(int t=1;t<n;t++){
          auto &old=g.T[t-1],&now=g.T[t];Mask from=old|g.late;
          if(old.none()&&now.none())continue;
          for(auto i=from._Find_first();i<Max;i=from._Find_next(i)){
            bool back=old[i];
            for(int r:idx[t][i]){
              auto&e=pairs[t][r];
              if(back){
                 if(!g.early[e.j]&&!now[e.j]){gap-=e.x;g.positive.push_back(e.id);}
              }else if(now[e.j]){gap+=e.x;g.negative.push_back(e.id);}
            }
          }
       }
       if(gap<.025||memory>12500000||gates.size()>=3900)continue;
       inc+=g.negative.size()+g.positive.size();memory+=g.negative.size()+g.positive.size();
       for(int t=1;t<n;t++)if(g.T[t].any()||g.T[t-1].any())maypay[t].push_back(int(gates.size()));
       g.loc=dim++;x.push_back(.021);worst=max(worst,gap);++kept;gates.push_back(move(g));
    }
    cerr<<"noreturn "<<kept<<" gap "<<worst<<" incidence "<<inc<<" elapsed "<<sec()<<'\n';
 }
 L verify(const VD&y){
    ensure(dim<500000,"integer guard");for(double a:y)ensure(isfinite(a),"finite prices");
    auto p=make_unique<array<array<L,Max>,Max>>();
    auto price=[](double a){ensure(isfinite(a)&&abs(a)<100.,"price range");return llround(Scale*a);};
    int id=n;for(auto [u,v,s]:cuts){
       L l=price(min(10.,y[id]*y[id])); ++id;
       if(s)(*p)[s-1][u]+=l;
       (*p)[s+1][v]-=l;
    }
    for(auto&a:pieces){
       L l=price(min(10.,y[a.loc]*y[a.loc]));
       if(a.s)(*p)[a.s-1][a.u]+=l;(*p)[a.e][a.v]-=l;
    }
    L total=base;
    for(int i=0;i<n;i++){
       L sum=-price(y[i]);total-=sum;
       for(int t=n-1;t>=0;t--){sum+=(*p)[t][i];(*p)[t][i]=sum;}
    }
    Best a[Max],b0[Max];
    for(int i:active[0])if(allowed[n][i])a[i].add(w[n][i]+(*p)[0][i],n);
    for(int t=1;t<n;t++){
       for(int m:at[t]){auto [i,j,s]=cuts[m-n];w[i][j]+=price(min(10.,y[m]*y[m]));}
       adjust(t,y,1);
       for(int j:active[t])b0[j]=Best{};
       for(int i:active[t-1])if(a[i].top!=-inf)
         for(int j:active[t])if(allowed[i][j]){
            L v=a[i].except(j);if(v!=-inf)b0[j].add(v+w[i][j]+(*p)[t][j],i);
         }
       for(int j:active[t])a[j]=b0[j];
       adjust(t,y,-1);
       for(int m:at[t]){auto [i,j,s]=cuts[m-n];w[i][j]-=price(min(10.,y[m]*y[m]));}
    }
    L best=-inf;for(int i:active[n-1])if(allowed[i][n]&&a[i].top!=-inf)best=max(best,a[i].top+w[i][n]);
    ensure(best!=-inf,"empty state");total+=best;
    ensure(total>=witness,"invalid certificate");record=min(record,total);return total;
 }
 void prepare(double t){
    tempo=t;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)q[i][j]=w[i][j]/Scale;
    for(int r=1;r<n;r++)for(E&e:pairs[r])e.w=q[e.i][e.j];
 }
 double objective(const VD&y,VD&gr){
    gr.assign(dim,0.);
    double ans=base/Scale;
    for(int i=0;i<n;i++){ans+=y[i];gr[i]=1.;}
    for(int t=0;t<n;t++)fill_n(b[t],n,0.);
    int id=n;
    for(auto [u,v,s]:cuts){
       double d=y[id]*y[id];++id;
       if(s)b[s-1][u]+=d;
       b[s+1][v]-=d;
    }
    for(auto&a:gates){
        double d=y[a.loc]*y[a.loc];
        for(int id:a.positive)marked[id]+=d;
        for(int id:a.negative)marked[id]-=d;
    }
    for(auto&a:pieces){
        double d=y[a.loc]*y[a.loc];
        if(a.s)b[a.s-1][a.u]+=d;b[a.e][a.v]-=d;
        for(int id:a.payment)marked[id]+=d;
    }
    for(int i=0;i<n;i++)b[n-1][i]-=y[i];
    for(int t=n-2;t>=0;t--)for(int i=0;i<n;i++)b[t][i]+=b[t+1][i];
    for(int t=0;t<n;t++){
        auto a=C[t],z=F[t];
        fill_n(z,n,-1.e40);
        if(!t){for(int i:active[t])if(allowed[n][i])z[i]=q[n][i]+b[t][i];}
        else{
           fill_n(a,n,0.);auto f=F[t-1];
           for(auto&e:pairs[t]){
               double d=marked[e.id];marked[e.id]=0.;
               if(e.cut)d+=y[e.cut]*y[e.cut];
               e.x=f[e.i]+e.w+d;z[e.j]=max(z[e.j],e.x);
           }
           for(auto&e:pairs[t]){
               double u=(e.x-z[e.j])/tempo;
               a[e.j]+=e.x=(u>=-28?exp(u):0.);
           }
           for(int i:active[t])if(a[i]>0)z[i]+=b[t][i]+tempo*log(a[i]);
        }
    }
    double m=-1e40;
    for(int i:active[n-1])if(allowed[i][n])m=max(m,F[n-1][i]+q[i][n]);
    double f=0;
    for(int i:active[n-1])f+=P[n-1][i]=allowed[i][n]?exp((F[n-1][i]+q[i][n]-m)/tempo):0;
    if(!(f>1e-250))return 1e100;
    ans+=m+tempo*log(f);for(int i:active[n-1])P[n-1][i]/=f;
    double r[Max];
    for(int t=n-1;t>0;t--){
       for(int j:active[t])r[j]=C[t][j]>1e-250?P[t][j]/C[t][j]:0;
       auto z=P[t-1];fill_n(z,n,0.);
       for(auto&e:pairs[t]){
           double u=e.x*r[e.j];z[e.i]+=u;
           edgeUse[e.id]=e.x=u;
           if(e.cut)gr[e.cut]+=2*y[e.cut]*u;
       }

    }
    for(int i=0;i<n;i++){
       double v=0;
       for(int t=0;t<n;t++)Hstar[t][i]=v+=(t>=Lo[i]&&t<=Hi[i]?P[t][i]:0.);
       gr[i]-=v;
    }
    id=n;
    for(auto [u,v,s]:cuts){
        gr[id]+=2*y[id]*((s?Hstar[s-1][u]:0.)-Hstar[s+1][v]);id++;
    }
    for(auto&a:pieces){
       double d=(a.s?Hstar[a.s-1][a.u]:0.)-Hstar[a.e][a.v];
       for(int id:a.payment)d+=edgeUse[id];
       gr[a.loc]=2*y[a.loc]*d;
    }
    for(auto&a:gates){
        double d=0;
        for(int id:a.positive)d+=edgeUse[id];
        for(int id:a.negative)d-=edgeUse[id];
        gr[a.loc]=2*y[a.loc]*d;
    }
    return ans;
 }
 void fit(int its,double temp,double deadline){
    prepare(temp);struct Step{VD s,y;double a,r;};deque<Step>cache;
    auto dot=[](const VD&x,const VD&y){return inner_product(x.begin(),x.end(),y.begin(),0.);};
    VD g,g2,d,z(dim);double val=objective(x,g),h=temp;int it=0;
    for(;it<its&&sec()<deadline;it++){
        d=g;
        for(auto p=cache.rbegin();p!=cache.rend();++p){
           p->a=p->r*dot(p->s,d);for(int i=0;i<dim;i++)d[i]-=p->a*p->y[i];
        }
        for(double&u:d)u*=h;
        for(auto&t:cache){
           double a=t.a-t.r*dot(t.y,d);for(int i=0;i<dim;i++)d[i]+=a*t.s[i];
        }
        double gd=dot(g,d);if(gd<1e-13)break;
        double step=1.,nv;
        for(;;){
           for(int i=0;i<dim;i++)z[i]=x[i]-step*d[i];
           nv=objective(z,g2);
           if(nv<=val-1e-4*step*gd||step<1e-8)break;
           step*=.5;
        }
        if(step<1e-8)break;
        Step q;q.s.resize(dim);q.y.resize(dim);
        for(int i=0;i<dim;i++){q.s[i]=z[i]-x[i];q.y[i]=g2[i]-g[i];}
        double sy=dot(q.s,q.y);
        if(sy>1e-14){q.r=1./sy;h=min(1.,sy/dot(q.y,q.y));cache.push_back(move(q));if(cache.size()>25)cache.pop_front();}
        x.swap(z);g.swap(g2);val=nv;
    }
    L t=verify(x);
    cerr<<"tau "<<temp<<" it "<<it<<" loss "<<val-witness/Scale<<" verified "<<(t-witness)/Scale<<" upper "<<exact::show(exact::ub(H,t-bill))<<" elapsed "<<sec()<<'\n';
 }
};
}
int main(int argc,char**argv){
 using namespace timed;
 try{
   ensure(argc>=2&&(argc<4||atoi(argv[3])>=1),"flat witness [width] [stride] [iterations] [end]");AstraTextReader r;ensure(r.load()&&r.finish(),"input");
   auto f=make_unique<Flow>();f->build(argv[1],argc>2?atoi(argv[2]):8,argc>3?atoi(argv[3]):20);
   int it=argc>4?atoi(argv[4]):80;
   double end=argc>5?atof(argv[5]):3.78;
   int turns=0;
   int span=argc>6?atoi(argv[6]):12;
   for(double t:{.020,.006,.003,.002,.0015,.0012,.001,.0009,.0008,.0007,.0006,.00055,.0005,.00045,.0004,.00035})if(sec()<end){
      f->fit(it,t,end);
      if(turns>0&&turns<6&&span>0&&sec()<end)f->addcuts(500,span,7,t*.6,turns);
      if(turns>0&&turns<15&&sec()<end)f->noreturn(.62+.044*(turns%6));
      turns++;
   }
   cout<<n<<" "<<f->H<<" "<<exact::show(exact::ub(f->H,f->base-f->bill))<<" "<<exact::show(exact::ub(f->H,f->record-f->bill))<<" "<<sec()<<'\n';
 }catch(exception&e){cerr<<e.what()<<'\n';return 2;}
}
