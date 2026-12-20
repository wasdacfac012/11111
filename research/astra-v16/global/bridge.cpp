#include "reader.hpp"
using namespace routing;
double points(const Seq&p){
 auto a=eval(p); if(a.bill>capB)return -1;
 return 100.*(Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-a.arcs.risk/500000.);
}
struct Bridge {
  #ifdef WIDE
  static constexpr int L=48;
#else
  static constexpr int L=16;
#endif
  double red[L+2][L+2];
  double H,rate,score[Max][Max],best=-1e100,until;
  int ap=0,miss=0,tried=0,success=0,proposals=0,positive=0;long long work=0;
  vector<double> memo;
  vector<signed char> trace;
  vector<I64> volume;
  Seq ans;
  struct Parent{
     Seq p;int pos[Max];
     double left[Max],right[Max];I64 tok[Max];
  };
  vector<Parent> pop;
  void add(const Seq&p){
     Parent a;
     a.p=p;a.left[0]=0;a.tok[0]=0;
     for(int i=0;i<n;i++){
        int x=p[i];a.pos[x]=i;
        a.left[i+1]=a.left[i]+score[i?p[i-1]:n][x]-rate*job[x].fee*a.tok[i];
        a.tok[i+1]=a.tok[i]+job[x].tok;
     }
     a.right[n]=0;
     for(int i=n-1;i>=0;i--)a.right[i]=a.left[n]-a.left[i]-score[i?p[i-1]:n][p[i]];
     pop.push_back(move(a));
  }
  struct Job{
     double rank;
     int a,b,i,j;
  };
  vector<Job> tests;
  bool allowed[Max][Max];
  double matching(int *nodes,int d){
    const int m=d+1;
    double u[L+2]{},v[L+2]{},cost[L+2];
    int mate[L+2],back[L+2];
    fill_n(mate,m+1,-1);
    for(int i=0;i<m;i++){
      int c=m;mate[m]=i;
      fill_n(cost,m,1e90);bool seen[L+2]{};
      do{
        seen[c]=true;
        double z=1e80;int next=-1;int row=mate[c],x=nodes[row];
        for(int j=0;j<m;j++)if(!seen[j]){
          int y=nodes[j+1];
          if(allowed[x][y]&&(row||j!=d||d==0)){
             double h=-score[x][y]-u[row]-v[j];
             if(h<cost[j])cost[j]=h,back[j]=c;
          }
          if(cost[j]<z)z=cost[j],next=j;
        }
        if(next<0)return -1e60;
        u[i]+=z;
        for(int j=0;j<m;j++)if(seen[j])u[mate[j]]+=z,v[j]-=z;else cost[j]-=z;
        c=next;
      }while(mate[c]!=-1);
      while(c!=m){mate[c]=mate[back[c]];c=back[c];}
    }
#ifdef WIDE
    for(int i=0;i<m;i++)for(int j=0;j<m;j++){
       int x=nodes[i],y=nodes[j+1];
       red[i][j]=allowed[x][y]&&(i||j!=d||!d)?max(0.,-score[x][y]-u[i]-v[j]):1.e60;
    }
#endif
    double h=0;for(int j=0;j<m;j++)h+=score[nodes[mate[j]]][nodes[j+1]];
    return h;
  }
  using Key=array<I64,L+5>;
  map<Key,Job> fused;
  void examine(int a,int b){
    auto &x=pop[a],&y=pop[b];int j=0;
    for(int i=1;i<n;i++){
       j=max(j,y.pos[x.p[i-1]]+1);
       // Leftmost possible endpoint in y. Only maximal i for this j,
       // then release a small guard band at both ends.
       if(j==n||j-i>L||y.pos[x.p[i]]<j)continue;
       if(j==i&&x.p[i-1]==y.p[j-1])continue;
       for(int halo:{0,2,4}){
          int from=max(0,i-halo),to=min(n,j+halo),d=to-from;if(d>L)break;
          int nodes[L+2],r=0;nodes[0]=from?x.p[from-1]:n;
          nodes[d+1]=to<n?y.p[to]:n;
          for(int t=from;t<to;t++)if(y.pos[x.p[t]]<to)nodes[++r]=x.p[t];
          if(r!=d){
            // The x suffix may contain some members at positions >=to.
            r=0;
            for(int t=to-1;t>=0&&r<d;t--)if(x.pos[y.p[t]]>=from)nodes[++r]=y.p[t];
          }
          assert(r==d);proposals++;
          double row=0,col=0,cols[L+2];fill_n(cols,d+2,-1e60);I64 minbill=0;
          for(int u=0;u<=d;u++){
             double h=-1e60;int s=nodes[u];
             for(int v=1;v<=d+1;v++)if(u!=v){
               int t=nodes[v];
               if(allowed[s][t]&&(u||v<=d||!d)){
                  h=max(h,score[s][t]);cols[v]=max(cols[v],score[s][t]);
               }
               if(u>0&&v<=d&&u<v){
                 I64 st=job[s].tok*job[t].fee,ts=job[t].tok*job[s].fee;
                 minbill+=preds[t][s]?st:preds[s][t]?ts:min(st,ts);
               }
             }
             if(u)minbill+=x.tok[from]*job[s].fee;
             row+=h;
          }
          for(int v=1;v<=d+1;v++)col+=cols[v];
          double bound=x.left[from]+y.right[to]+min(row,col)-rate*minbill;
          if(bound>pop[0].left[n]+1.e-5){
            positive++;
            bound=x.left[from]+y.right[to]+matching(nodes,d)-rate*minbill;
            if(bound<=pop[0].left[n]+1.e-5)continue;
            ap++;
            Key key{};key[L+4]=x.tok[from];key[0]=from;key[1]=to;key[2]=nodes[0];key[3]=nodes[d+1];
            sort(nodes+1,nodes+d+1);for(int h=1;h<=d;h++)key[h+3]=nodes[h];
            auto &z=fused[key];
            double rank=(bound-pop[0].left[n])/pow(1.+d,1.32);
            if(rank>z.rank)z={rank,a,b,from,to};
          }
       }
    }
  }
#ifdef WIDE
#include "loss.inc"
#else
  void run(Job z){
    auto &A=pop[z.a],&B=pop[z.b];
    int i=z.i,j=z.j,d=j-i;
    int prev=i?A.p[i-1]:n,next=j<n?B.p[j]:n;
    int task[L],r=0,in[L]{};
    for(int t=0;t<j;t++)if(A.pos[B.p[t]]>=i)task[r++]=B.p[t];
    assert(r==d);tried++;
    for(int x=0;x<d;x++)for(int y=0;y<x;y++)if(preds[task[x]][task[y]])in[x]|=1<<y;
    int end=(1<<d)-1;volume.resize(end+1);volume[0]=A.tok[i];
    memo.resize((end+1)*d);trace.resize((end+1)*d);
    for(int s=1;s<=end;s++){
      if(!(s&2047)&&sec()>=until)return;
      int count=__builtin_popcount(s);
      volume[s]=volume[s&(s-1)]+job[task[__builtin_ctz(s)]].tok;
      work+=count;
      for(int f=s;f;f&=f-1){
         int a=__builtin_ctz(f),x=task[a],b=s^(1<<a);
         int pos=i+count-1,via=-1;double v=-1e60;
         if(!(in[a]&~s)&&Lo[x]<=pos&&pos<=Hi[x]){
            if(!b)v=score[prev][x];
            for(int k=b;k;k&=k-1){
               int c=__builtin_ctz(k);double h=memo[b*d+c]+score[task[c]][x];
               if(h>v)v=h,via=c;
            }
         }
         memo[s*d+a]=v-rate*volume[b]*job[x].fee;trace[s*d+a]=via;
      }
    }
    double u=-1e60;int via=-1;
    if(d==0)u=score[prev][next];
    for(int a=0;a<d;a++){
       double h=memo[end*d+a]+score[task[a]][next];
       if(h>u)u=h,via=a;
    }
    if(A.left[i]+B.right[j]+u<pop[0].left[n]-1.e-3)return;
    Seq w(n);copy_n(A.p.begin(),i,w.begin());copy(B.p.begin()+j,B.p.end(),w.begin()+j);
    for(int t=j-1;t>=i;t--){
       if(via<0)return;
       w[t]=task[via];int k=trace[end*d+via];end^=1<<via;via=k;
    }
    double pt=points(w);if(pt>best+1.e-12)best=pt,ans=w,success++;
  }
#endif
  Seq search(vector<Seq>&pool,double deadline){
    until=deadline;
    sort(pool.begin(),pool.end(),[](auto&x,auto&y){return points(x)>points(y);});
    ans=pool[0];best=points(ans);H=max(1,Q+eval(ans).arcs.gain);rate=H/capB;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       score[i][j]=arc[i][j].gain-H*arc[i][j].risk/500000.;
       allowed[i][j]=i==n||j==n||(i!=j&&Lo[i]<Hi[j]&&Hi[i]+1>=Lo[j]&&!preds[i][j]&&(succs[i]&preds[j]).none());
    }
    for(auto&p:pool){
      add(p);
#ifdef WIDE
      if(pop.size()>=7)break;
#endif
    }
    for(int x=0;x<int(pop.size());x++)for(int y=0;y<=x;y++)if(x!=y&&sec()<until-.03){
       examine(x,y);examine(y,x);
    }
    for(auto& [key,z]:fused)tests.push_back(z);
    sort(tests.begin(),tests.end(),[](auto&x,auto&y){return x.rank>y.rank;});
    for(auto z:tests)if(sec()<until-.003)run(z);else break;
    return ans;
  }
};
int main(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 ifstream src(argv[1]);vector<Seq> pool;Seq q(n);double before=-1;
 while(src>>q[0]){
   for(int i=1;i<n;i++)src>>q[i];for(int&i:q)--i;
   if(points(q)>0&&find(pool.begin(),pool.end(),q)==pool.end())pool.push_back(q),before=max(before,points(q));
 }
 if(pool.empty())return 3;
 auto b=make_unique<Bridge>();q=b->search(pool,sec()+atof(argv[2]));
 cerr<<setprecision(12)<<argv[1]<<" "<<pool.size()<<" "<<b->proposals<<" "<<b->positive<<" "<<b->ap<<" "<<b->fused.size()<<" "<<b->tried<<" "<<b->work<<" "<<b->success<<" "<<before<<" "<<points(q)-before<<" "<<sec()<<"\n";
#ifdef WIDE
 cerr<<"stopped="<<b->miss<<" final="<<b->ended<<endl;
#endif
 for(auto i:q)cout<<i+1<<" ";
 return 0;
}
