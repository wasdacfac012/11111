// Independent developer prototype. Input instance on stdin, one-based pool in argv[1].
#include <bits/stdc++.h>
using namespace std;
using Clock=chrono::steady_clock;const auto startTime=Clock::now();
double elapsed(){return chrono::duration<double>(Clock::now()-startTime).count();}
using L=long long;using Seq=vector<int>;
constexpr int N=501;constexpr double BAD=-1.e95;
struct Value{L cost=0,g=0,r=0;double score=-1;};
struct Job{int o=0,p=0,l=0,h=0;};
struct Arc{int g=0,r=0;};
struct Slot{int l,h,t;L init,after;double base;unsigned perm;};
struct Cell{double key=BAD;int prev=-1;};
struct Step{int prev,out,in;};
struct Packet{int o=0,p=0,early=0,late=N;};
struct Option{double delta=BAD;unsigned order=0;};
struct Engine{
 mt19937 rng{762343};int n,Q=0;L B,fixed=0;
 Job data[N];Arc edges[N][N];Seq pre[N],post[N];bitset<N> parents[N];
 int at[N],owner[N],d;
 double gain[N][N],rate,stop=1e90;
 vector<Slot> blocks;Seq p,items;
 Packet info[N];Option moves[N][N];Cell dp[N][N];bool forbid[N][N];
 vector<Step> log;
 int rounds=0,complete=0,updates=0,budgetbad=0,maxD=0,bestD=0;
 L considered=0,changes=0,labels=0;
 double bestOther=-1;
 static int scaled(double x){return int(llround(x*1000));}
 bool load(){
    int first;if(!(cin>>n>>first>>B)||n<2||n>500)return false;
    for(int i=0;i<n;i++){
      double q;int c;auto&x=data[i];cin>>q>>x.o>>x.p>>c;Q+=scaled(q);
      fixed+=L(x.o)*c+L(first)*x.p;
    }
    for(int k=0;k<2;k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++){
      double a;cin>>a;auto&e=edges[i][j];(k?e.r:e.g)=scaled(a);
    }
    int count;cin>>count;while(count--){
       int x,y;cin>>x>>y;--x;--y;pre[y].push_back(x);post[x].push_back(y);parents[y].set(x);
    }
    for(int i=0;i<n;i++)cin>>data[i].l>>data[i].h,--data[i].l,--data[i].h;
    return bool(cin);
 }
 Value evaluate(const Seq&q){
    Value v;v.cost=fixed;bitset<N> seen;int last=n;L tok=0;
    for(int i=0;i<n;i++){
       int x=q[i];if(x<0||x>=n||seen[x]||(parents[x]&~seen).any())throw runtime_error("invalid permutation");
       auto&a=data[x];if(i<a.l||i>a.h)throw runtime_error("invalid window");
       v.cost+=tok*a.p;tok+=a.o;v.g+=edges[last][x].g;v.r+=edges[last][x].r;seen.set(x);last=x;
    }
    if(v.cost<=B)v.score=100.*(Q+v.g)/(Q+100000*(n-1))*exp(-double(v.cost)/B-v.r/500000.);
    return v;
 }
 void setup(int width,int packet,int offset){
    blocks.clear();items.clear();log.clear();d=packet;
    L O[N]{},P[N]{};
    for(int i=0;i<n;i++){
        at[p[i]]=i;O[i+1]=O[i]+data[p[i]].o;P[i+1]=P[i]+data[p[i]].p;
    }
    for(int l=offset;l<n;){
       int span=(width?width:2+int(rng()%4));int h=min(l+span,n),t=min(h+1,n);Slot a{l,h,t,O[l],P[t],0,0};
       for(int x=l;x+d<=h;x++){
           items.push_back(x);owner[x]=blocks.size();info[x]={};
           auto&v=info[x];
           for(int i=x;i<x+d;i++){
              int u=p[i];v.o+=data[u].o;v.p+=data[u].p;
              for(int k:pre[u])if(at[k]<x||at[k]>=x+d)v.early=max(v.early,at[k]+1);
              for(int k:post[u])if(at[k]<x||at[k]>=x+d)v.late=min(v.late,at[k]);
           }
       }
       blocks.push_back(a);l=t;
    }
    for(int x:items)for(int y:items){
       dp[x][y]={};moves[x][y]={};
       bool z=false;for(int i=x;i<x+d;i++)for(int j=y;j<y+d;j++)z|=parents[p[j]][p[i]];
       forbid[x][y]=z;
    }
 }
 int task(int pos,int out,int in)const{return p[pos>=out&&pos<out+d?in+pos-out:pos];}
 Option inside(const Slot&a,int out,int in){
    int z=a.h-a.l,order[7],need[7]{},allowed[7]{};
    for(int i=0;i<z;i++){
       int u=order[i]=task(a.l+i,out,in);auto&v=data[u];
       if(v.h<a.l||v.l>=a.h||(a.h<n&&parents[u][p[a.h]]))return {};
       for(int j=max(0,v.l-a.l);j<z&&a.l+j<=v.h;j++)allowed[j]|=1<<i;
    }
    for(int i=0;i<z;i++)for(int j=0;j<z;j++)if(parents[order[i]][order[j]])need[i]|=1<<j;
    int left=a.l?p[a.l-1]:n,right=a.h<n?p[a.h]:n;
    Option best;
    auto dfs=[&](auto&&self,int depth,int mask,int last,L tok,double score,unsigned text)->void{
       if(depth==z){
          score+=gain[last][right]-rate*(tok*data[right].p);
          if(score>best.delta)best={score,text};return;
       }
       for(int s=allowed[depth]&~mask;s;s&=s-1){
          int i=__builtin_ctz(s);if(need[i]&~mask)continue;int u=order[i];
          self(self,depth+1,mask|(1<<i),u,tok+data[u].o,score+gain[last][u]-rate*(tok*data[u].p),text*8+i);
       }
    };
    dfs(dfs,0,0,left,0,0,0);return best;
 }
 void relax(Cell&dst,Cell src,double delta,int e,int x){
    ++considered;if(src.key+delta<=dst.key)return;
    dst={src.key+delta,int(log.size())};log.push_back({src.prev,e,x});changes++;
 }
 void decode(Seq&q,const Slot&a,int e,int x,unsigned perm){
    for(int i=a.h-1;i>=a.l;i--){q[i]=task(a.l+(perm&7),e,x);perm>>=3;}
 }
 Seq solve(){
    Cell empty{0,-1};Seq q=p;
    for(auto&a:blocks){
       if(elapsed()>stop)return {};
       auto same=inside(a,n,n);assert(same.delta>BAD/2);a.base=same.delta;a.perm=same.order;
       decode(q,a,n,n,same.order);
       int prev[501],future[501],left=0,right=0;
       for(int u:items){
          if(u<a.l&&info[u].late>=a.l)prev[left++]=u;
          if(u>=a.t&&info[u].early<=a.h)future[right++]=u;
       }
       for(int e=a.l;e+d<=a.h;e++){
          auto gen=[&](int x){
             auto opt=inside(a,e,x);if(opt.delta<=BAD/2)return;
             opt.delta-=a.base+rate*(a.init*(info[x].p-info[e].p)-a.after*(info[x].o-info[e].o));
             moves[e][x]=opt;
          };
          for(int i=0;i<left;i++)gen(prev[i]);
          for(int k=0;k<right;k++)gen(future[k]);
       }
       Cell finish=empty;
       // Stage one reads all old states before any carry key is overwritten.
       for(int e=a.l;e+d<=a.h;e++){
          for(int i=0;i<left;i++){
             int x=prev[i];Cell src=dp[x][e];if(src.key<=BAD/2)continue;
             ++labels;auto c=moves[e][x];
             if(c.delta>BAD/2)relax(finish,src,c.delta-rate*L(info[e].o-info[x].o)*(info[x].p-info[e].p),e,x);
          }
          if(info[e].late<a.t)continue;
          for(int k=0;k<right;k++){
             int y=future[k];if(forbid[e][y])continue;
             auto &dest=dp[e][y];auto c=moves[e][y];
             if(c.delta>BAD/2)relax(dest,empty,c.delta,e,y);
             for(int i=0;i<left;i++){
                int x=prev[i];Cell src=dp[x][y];if(src.key<=BAD/2)continue;
                auto u=moves[e][x];if(u.delta>BAD/2)
                    relax(dest,src,u.delta-rate*L(info[y].o-info[x].o)*(info[x].p-info[e].p),e,x);
             }
          }
       }
       for(int i=0;i<left;i++){
          int x=prev[i];if(info[x].late<a.t)continue;
          for(int e=a.l;e+d<=a.h;e++){
             auto src=dp[x][e];if(src.key<=BAD/2)continue;
             for(int k=0;k<right;k++){
                int y=future[k];if(forbid[x][y])continue;
                auto c=moves[e][y];if(c.delta>BAD/2)
                    relax(dp[x][y],src,c.delta-rate*L(info[e].o-info[x].o)*(info[y].p-info[e].p),e,y);
             }
          }
       }
       empty=finish;
    }
    for(int id=empty.prev;id>=0;){
       auto e=log[id];decode(q,blocks[owner[e.out]],e.out,e.in,moves[e.out][e.in].order);id=e.prev;
    }
    return q;
 }
 static int changed(const Seq&a,const Seq&b){
    int s[N];int n=a.size(),x=n;for(int y:a)s[x]=y,x=y;s[x]=n;
    int k=0;x=n;for(int y:b)k+=s[x]!=y,x=y;return k+(s[x]!=n);
 }
 Seq run(Seq ref,double limit){
    stop=limit;Seq answer=ref;auto best=evaluate(ref);
    while(elapsed()<stop-.010){
       int scheme=rounds%8;
       int width=scheme<3?3:scheme<6?4:5,packet=scheme%3==0?2:1;
       int offset=(rounds/8+scheme)%(width+1);
       if(rounds>=16){width=0;offset=rng()%5;packet=1+rng()%2;}
       p=answer;
       L h=max(1LL,Q+best.g);rate=double(h)/B;
       if(best.cost>B*.9999&&rounds%2)rate*=10;
       for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)gain[i][j]=edges[i][j].g-double(h)*edges[i][j].r/500000.;
       setup(width,packet,offset);rounds++;
       auto q=solve();if(q.empty())break;complete++;auto f=evaluate(q);
       if(f.cost>B)budgetbad++;
       if(q!=p){maxD=max(maxD,changed(q,p));bestOther=max(bestOther,f.score);}
       if(f.score>best.score+1e-11)updates++,best=f,answer=q;
    }
    bestD=changed(answer,ref);return answer;
 }
};
#ifndef LEDGER_TEST
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 auto s=make_unique<Engine>();if(argc!=4||!s->load())return 2;
 ifstream file(argv[1]);Seq p(s->n);for(int&x:p){if(!(file>>x))return 3;--x;}
 auto base=s->evaluate(p);if(base.score<0)return 4;
 auto q=s->run(p,min(1.82,atof(argv[2])));auto v=s->evaluate(q);
 ofstream out(argv[3]);for(int x:q)out<<x+1<<" ";
 cout<<fixed<<setprecision(12)<<base.score<<","<<v.score<<","<<v.score-base.score<<","<<s->rounds<<","<<s->complete<<","<<s->updates<<","<<s->budgetbad<<","<<s->maxD<<","<<s->bestD<<","<<s->bestOther<<","<<s->considered<<","<<s->changes<<","<<elapsed()<<"\n";
}
#endif
