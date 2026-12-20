#define PROJECT_CORE
#include "cold.cpp"
using namespace routing;
struct Reserve {
  struct List {Seq order;int a,b;};
  List out[Max],in[Max];
  double w[Max][Max],H;
  I64 extra[Max][Max];
  double points(const Seq&p){
     auto s=eval(p);if(s.bill>capB)return -1;
     return 100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.);
  }
  void build(double h){
     H=h;
     for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
        w[i][j]=arc[i][j].gain-H*arc[i][j].risk/500000.;
        if(i<n&&j<n)extra[i][j]=max<I64>(0,job[i].tok*job[j].fee-job[j].tok*job[i].fee);
        if(i==j)continue;
        if(i==n&&Lo[j]>0)continue;
        if(j==n&&Hi[i]<n-1)continue;
        if(i!=n&&j!=n&&(preds[i][j]||(succs[i]&preds[j]).any()||Lo[i]>=Hi[j]||Hi[i]+1<Lo[j]))continue;
        out[i].order.push_back(j);in[j].order.push_back(i);
     }
     for(int i=0;i<=n;i++){
        sort(out[i].order.begin(),out[i].order.end(),[&](int a,int b){return w[i][a]>w[i][b];});
        sort(in[i].order.begin(),in[i].order.end(),[&](int a,int b){return w[a][i]>w[b][i];});
     }
  }
  struct Top{
    int first;double best,delta;
    double missing(int x)const{return first==x?delta:0;}
  };
  Seq run(int mode,double mu){
    bool row[Max],col[Max],alive[Max];int pa[Max],pb[Max];I64 fore[Max]{},aft[Max]{};
    for(int i=0;i<=n;i++){
        row[i]=col[i]=true;alive[i]=i<n;
        out[i].a=in[i].a=0;out[i].b=in[i].b=1;
        pa[i]=pre[i].size();pb[i]=post[i].size();
        if(i<n)for(int j=0;j<n;j++)fore[i]+=extra[i][j],aft[i]+=extra[j][i];
    }
    Seq q(n);
    for(int lo=0,hi=n-1,L=n,R=n;lo<=hi;){
        int ends[Max]{},begs[Max]{};
        int early=hi,late=lo;
        for(int i=0;i<n;i++)if(alive[i]){ends[min(hi,Hi[i])]++;begs[max(lo,Lo[i])]++;}
        for(int j=lo,c=0;j<=hi;j++)if((c+=ends[j])>=j-lo+1){early=j;break;}
        for(int j=hi,c=0;j>=lo;j--)if((c+=begs[j])>=hi-j+1){late=j;break;}
        double harmCol[Max]{},harmRow[Max]{};
        Top o[Max],a[Max];
        auto get=[&](List&s,bool forward,int x)->Top{
           auto valid=[&](int k){
              int v=s.order[k];if(forward?!col[v]:!row[v])return false;
              int u=forward?x:v,y=forward?v:x;
              if(!alive[u]||!alive[y])return true;
              return Lo[u]<hi&&Hi[y]>lo;
           };
           int size=s.order.size();
           while(s.a<size&&!valid(s.a))s.a++;
           if(s.a==size)return {-1,-1e15,0};
           s.b=max(s.b,s.a+1);while(s.b<size&&!valid(s.b))s.b++;
           auto val=[&](int k){int v=s.order[k];return forward?w[x][v]:w[v][x];};
           return {s.order[s.a],val(s.a),s.b==size?300000.:val(s.a)-val(s.b)};
        };
        for(int i=0;i<=n;i++){
           if(row[i]){o[i]=get(out[i],true,i);if(o[i].first>=0)harmCol[o[i].first]+=o[i].delta;}
           if(col[i]){a[i]=get(in[i],false,i);if(a[i].first>=0)harmRow[a[i].first]+=a[i].delta;}
        }
        int pick[2]={-1,-1};double best[2]={1e80,1e80},next[2]={1e80,1e80};
        for(int i=0;i<n;i++)if(alive[i]){
          for(int d:{0,1}){
             if(!d&&(pa[i]||Lo[i]>lo||min(Hi[i],hi)>early))continue;
             if(d&&(pb[i]||Hi[i]<hi||max(Lo[i],lo)<late))continue;
             int x=d?i:L,y=d?R:i;
             double rc=o[x].best-w[x][y]+harmCol[y]-o[x].missing(y);
             double cc=a[y].best-w[x][y]+harmRow[x]-a[y].missing(x);
             double cost=(rc+cc)*.5+H*mu*invB*(d?aft[i]:fore[i]);
             if(cost<best[d])next[d]=best[d],best[d]=cost,pick[d]=i;
             else next[d]=min(next[d],cost);
          }
        }
        int d=0;
        if(mode==1)d=1;
        if(mode==2)d=hi>=4*n/5;
        if(mode==3)d=next[1]-best[1]>next[0]-best[0];
        if(mode==4)d=hi>=4*n/5||(lo>=2*n/5&&hi>=3*n/5);
        if(mode==5)d=hi>=4*n/5||next[1]-best[1]>next[0]-best[0];
        int x=pick[d];if(x<0)return {};
        if(d){q[hi--]=x;col[R]=false;row[x]=false;R=x;}
        else {q[lo++]=x;row[L]=false;col[x]=false;L=x;}
        alive[x]=false;
        for(int v:pre[x])pb[v]--;
        for(int v:post[x])pa[v]--;
        for(int j=0;j<n;j++)if(alive[j])fore[j]-=extra[j][x],aft[j]-=extra[x][j];
    }
    return q;
  }
};
int main(){
 AstraTextReader in;if(!in.load()||!in.finish()||n<2)return 2;
 auto s=make_unique<Reserve>();s->build(max(1,Q+73000*(n-1)));
 double high=-1;Seq ans;
 for(int m=0;m<=5;m++){
    double best=-1;
    for(double mu:{.25,.7,1.,2.,5.,18.,80.,1000.,100000.}){
       auto p=s->run(m,mu);double v=s->points(p);
       best=max(best,v);if(v>high)high=v,ans=p;
    }
    cerr<<setprecision(12)<<best<<" ";
 }
 cerr<<sec()<<"\n";if(ans.empty())return 3;for(int x:ans)cout<<x+1<<" ";
}
