// Development-only dual diagnostic. Mixed rank/arc cuts, no solution oracle.
#include "primal_model.hpp"
#include "rank_transition_cut.hpp"
using namespace routing;
using astra_inc::Assignment;
using astra_inc::Matrix;
using astra_primal::JointModel;
using I=long long;
struct Cut {vector<unsigned char>s;vector<int> q;int violation=0;};
Cut cutOf(const Assignment&a,const Assignment&d) {
    auto r=rankcuts::integralSegments(a.mate,d.mate);
    Cut c{r.s,vector<int>(n),r.strongest};
    vector<int> z(n+1),l(n);
    for(int i=0;i<n;i++)if(c.s[i])z[d.mate[i]]=1;
    for(int t=0;t<n;t++)l[t]=z[t]>z[t+1];
    for(int t=0;t<n;t++)c.q[t]=l[t]-(t?l[t-1]:0);
    return c;
}
int slack(const Assignment&a,const Assignment&d,const Cut&c){
    int s=0;
    for(int i=0;i<n;i++)if(c.s[i]){
        int j=a.mate[i];s+=(j==n||!c.s[j]);s-=c.q[d.mate[i]];
    }return s;
}
struct Pair{
    Assignment a,d; I value()const{return a.score+d.score;}
};
Pair price(const Pair&base,const Cut&c,I lam){
    auto A=make_shared<Matrix>(n+1),D=make_shared<Matrix>(n);
    A->w=base.a.matrix->w;D->w=base.d.matrix->w;
    for(int i=0;i<n;i++)if(c.s[i]){
        for(int j=0;j<=n;j++)if((j==n||!c.s[j])&&(*A)(i,j)!=astra_inc::FORBIDDEN)(*A)(i,j)+=lam;
        for(int t=0;t<n;t++)if((*D)(i,t)!=astra_inc::FORBIDDEN)(*D)(i,t)-=lam*c.q[t];
    }
    Pair p;if(!p.a.solve(A)||!p.d.solve(D))throw runtime_error("cut matching");
    return p;
}
I routeSlack(const Seq&p,const Cut&c) {
    int cross=0,rank=0;
    for(int t=0;t<n;t++)if(c.s[p[t]]) {
        cross+=t==n-1||!c.s[p[t+1]];
        rank+=c.q[t];
    }
    return cross-rank;
}
// Exact right derivative at zero: maximize cut slack on the equality
// graphs of both optimal AP duals. If >= 0, convexity proves that no
// nonnegative multiplier for this one cut reduces the current bound.
int rightDerivative(const Pair&base,const Cut&c){
    auto A=make_shared<Matrix>(n+1),D=make_shared<Matrix>(n);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
        I w=base.a.weight(i,j);
        if(w!=astra_inc::FORBIDDEN && base.a.u[i]+base.a.v[j]==w)
           (*A)(i,j)=i<n&&c.s[i]&&(j==n||!c.s[j]);
    }
    for(int i=0;i<n;i++)for(int t=0;t<n;t++){
        I w=base.d.weight(i,t);
        if(w!=astra_inc::FORBIDDEN&&base.d.u[i]+base.d.v[t]==w)
            (*D)(i,t)=c.s[i]?-c.q[t]:0;
    }
    Pair p;if(!p.a.solve(A)||!p.d.solve(D))throw runtime_error("tight graph");
    return p.value();
}
int main(int argc,char**argv){
    AstraTextReader in;if(!in.load()||!in.finish())return 2;
    if(argc<2||n<2)return 2;
    try{
      ifstream file(argv[1]);Seq p(n);for(int&i:p){file>>i;--i;}
      auto ev=eval(p);if(!file||ev.bill>capB||Q+ev.arcs.gain<=0)return 3;
      double stop=argc>2?atof(argv[2]):3.85;
      int maxCuts=argc>3?atoi(argv[3]):20;
      astra_primal::initPairCost();
      I mu=astra_primal::rootLower*100>=capB*97?8*M:astra_primal::rootLower*100>=capB*90?3*M:M;
      JointModel m;if(!m.build(p,mu,min(1.35,stop*.35),8))return 4;
      Pair cur{m.arcInit,m.slotInit};
      I start=cur.value();int iterations=0,evals=0,accepted=0,startV=0,lastV=0,firstDerivative=0,stationary=0;
      vector<pair<Cut,I>> cuts;
      for(;iterations<maxCuts&&sec()<stop-.15;iterations++){
        Cut c=cutOf(cur.a,cur.d);int sl=slack(cur.a,cur.d,c);
        if(sl!=-c.violation||routeSlack(p,c)<0)throw runtime_error("cut certificate mismatch");
        if(!iterations)startV=c.violation;
        lastV=c.violation;
        if(sl>=0)break;
        int der=rightDerivative(cur,c);if(!iterations)firstDerivative=der;
        if(der>=0){++stationary;break;}
        Pair best=cur;I bestLam=0,lo=0,hi=1;
        // One-dimensional convex AP dual. Bracket from an analytically
        // normalized starting price; retain best among examined integer points.
        int probes=0;
        while(probes<8&&sec()<stop-.10) {
           Pair z=price(cur,c,hi);++evals;++probes;
           int dz=slack(z.a,z.d,c);
           if(z.value()<best.value()){best=move(z);bestLam=hi;}
           if(dz>=0)break;
           lo=hi;hi*=16;
        }
        for(int k=0;k<5&&lo+1<hi&&sec()<stop-.10;k++){
           I mid=(lo+hi)/2;
           Pair z=price(cur,c,mid);++evals;
           int dz=slack(z.a,z.d,c);
           if(z.value()<best.value()){best=move(z);bestLam=mid;}
           if(dz<0)lo=mid;else hi=mid;
        }
        if(bestLam==0)break;
        cur=move(best);cuts.push_back({std::move(c),bestLam});++accepted;
      }
      // Both matrices remain exact APs; cumulative nonnegative cut multipliers
      // preserve an upper bound. Verify the incumbent's weighted integer sum.
      I sw=0;int a=n;
      for(int t=0;t<n;t++){int b=p[t];sw+=(*cur.a.matrix)(a,b)+(*cur.d.matrix)(b,t);a=b;}
      sw+=(*cur.a.matrix)(a,n);
      if(sw>cur.value())throw runtime_error("witness exceeds matching");
      cout<<fixed<<setprecision(12)<<n<<','<<astra_primal::score(ev)<<','<<m.ubScore(start)<<','<<m.ubScore(cur.value())<<','<<startV<<','<<lastV<<','<<accepted<<','<<evals<<','<<sec()<<','<<firstDerivative<<','<<stationary<<'\n';
      // Optional full integer-route verification on small instances:
      if(n<=8){
          Seq q(n);iota(q.begin(),q.end(),0);
          int checked=0;
          do{auto e=eval(q);if(e.bill>capB)continue;
              for(auto &v:cuts)if(routeSlack(q,v.first)<0)throw runtime_error("valid route cut");
              long double sc=astra_primal::score(e);
              if(sc>m.ubScore(cur.value())+1e-9)throw runtime_error("upper below route");
              ++checked;
          }while(next_permutation(q.begin(),q.end()));
          cerr<<"checked "<<checked<<" feasible routes\n";
      }
    }catch(const exception&e){cerr<<e.what()<<'\n';return 5;}
}
