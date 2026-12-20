// Initial whole permutation via prices of the adjacency relaxation. No external route.
#define CLOSURE_COMPRESS
#include "../../pareto/orient/closure.hpp"
#include "../../pareto/certmatch.hpp"
using namespace orientation;
struct Planner{
 Quote q;
 certmatch::Table a;
 L start[Max]{},finish[Max]{},left[Max][Max]{},right[Max][Max]{};
 double H;
 void prepare(){
    H=max(1.,Q+90000.*(n-1));
    for(int i=0;i<n;i++)for(int k=0;k<n;k++){
       left[i][k]=q.D[k][i]+2*q.add[i][k];
       right[i][k]=q.D[i][k];
       start[i]+=right[i][k];finish[i]+=left[i][k];
    }
    a.n=n+1;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       a.cost[i][j]=certmatch::inf;
       if(i==j)continue;
       L cost=0;
       if(i==n){if(Lo[j]!=0||q.past[j].any())continue;cost=start[j];}
       else if(j==n){if(Hi[i]!=n-1||q.future[i].any())continue;cost=finish[i];}
       else{
          int lo=max(Lo[i],Lo[j]-1),hi=min(Hi[i],Hi[j]-1);
          if(lo>hi||q.past[i][j]||(q.future[i]&q.past[j]).any())continue;
          cost=2*(q.D[i][j]+q.add[j][i]);
          Mask before=q.past[i]|q.past[j],after=q.future[i]|q.future[j];
          for(int x=0;x<n;x++)if(x!=i&&x!=j){
             L l=left[i][x]+left[j][x],r=right[i][x]+right[j][x];
             if(before[x]||Hi[x]<=lo+1)cost+=l;
             else if(after[x]||Lo[x]>=hi)cost+=r;
             else cost+=min(l,r);
          }
       }
       a.cost[i][j]=llround(1000.*(H*(max(0LL,cost)/(8.*capB)+arc[i][j].risk/500000.)-arc[i][j].gain));
    }
    if(!a.solve())throw logic_error("no assignment");
 }
 Seq route(int mode){
    Seq p;Quote::State s;s.start(q);
    int i=n;
    for(int t=0;t<n;t++){
       int due[Max]{},last=n-1,x=-1;
       for(int k=0;k<n;k++)if(!s.seen[k])++due[Hi[k]];
       for(int h=t,v=t;h<n;h++)if((v+=due[h])>h){last=h;break;}
       double best=1e100;
       for(int j=0;j<n;j++)if(!s.seen[j]&&Lo[j]<=t&&t<=Hi[j]&&Hi[j]<=last&&(q.past[j]&~s.seen).none()&&a.cost[i][j]<certmatch::inf){
          if(s.value+s.inc[j]>2*capB)continue;
          double loss=H*(s.inc[j]/(2.*capB)+arc[i][j].risk/500000.)-arc[i][j].gain;
          if(mode)loss+=(a.v[i]-a.v[j])*.001;
          if(loss<best)best=loss,x=j;
       }
       if(x<0)return {};
       s.take(q,x);p.push_back(x);i=x;
    }
    assert(2*eval(p).bill==s.value);
    return p;
 }
};
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 auto m=make_unique<Planner>();int mode=argc>1?atoi(argv[1]):2;
 m->q.setup(mode==2);m->prepare();
 Seq p=m->route(mode);
 cerr<<"links="<<m->q.links<<" flow="<<m->q.gain<<" directed="<<p.size()<<" sec="<<sec()<<"\n";
 if(p.empty()||eval(p).bill>capB)return 3;
 for(int x:p)cout<<x+1<<' ';cout<<'\n';
}
