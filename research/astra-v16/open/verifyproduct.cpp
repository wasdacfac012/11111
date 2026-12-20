#include "io.hpp"
#include "meet.hpp"
#include "multi.hpp"
using namespace routing;
using W=__int128;
int main(){
  mt19937 g(3650998);long long all=0,allowed=0,legal=0,paircount=0,complete=0,hits=0;
  auto A=make_unique<meet16::Product>();auto F=make_unique<multi16::Family>();
  for(int test=0;test<400;test++){
    n=3+test%6;int count=2+(test/6)%4;
    bool compress=test%4!=0;
    Q=20000+g()%150000;fixedBill=1+g()%1000000;
    vector<Seq> S(count,Seq(n));iota(S[0].begin(),S[0].end(),0);
    shuffle(S[0].begin(),S[0].end(),g);
    for(int i=1;i<count;i++){
      S[i]=S[0];int z=1+g()%(2*n);
      while(z--)swap(S[i][g()%n],S[i][g()%n]);
    }
    int pos[5][10];
    for(int i=0;i<count;i++)for(int j=0;j<n;j++)pos[i][S[i][j]]=j;
    bool before[10][10],join[10][10]; for(int i=0;i<n;i++)preds[i].reset();
    for(int i=0;i<n;i++){
      Lo[i]=n-1;Hi[i]=0;
      for(int p=0;p<count;p++)Lo[i]=min(Lo[i],pos[p][i]),Hi[i]=max(Hi[i],pos[p][i]);
      if(test%7==0)Lo[i]=0,Hi[i]=n-1;
      job[i]={int(g()%50001),int(1+g()%10000)};
      for(int j=0;j<n;j++){
        arc[i][j]={int(g()%100001),int(g()%1001)};
        before[i][j]=true;join[i][j]=compress;
        for(int p=0;p<count;p++){
          before[i][j]&=pos[p][i]<pos[p][j];join[i][j]&=pos[p][i]+1==pos[p][j];
        }
        if(before[i][j]&&g()%5==0)preds[j][i]=1;
      }
      arc[i][n]=arc[n][i]={};
    }
    capB=0;
    for(auto&p:S)capB=max(capB,eval(p).bill);invB=1./capB;
    assert(F->solve(S,sec()+1.,500000,compress));
    if(count==2){
      assert(A->solve(S[0],S[1],sec()+1.,500000,compress));
      assert(A->states==F->graph[F->root].sets&&A->nodes==F->graph[F->root].labels+1);
      assert(A->optimum==F->top);++paircount;
    }
    int h=F->H;
    W offset=0;
    for(int i=1;i<=F->m;i++){
       I64 total=0;
       for(int t=0;t<F->block[i].size;t++){
          int j=F->order[F->begin[i]+t];if(t){
            auto a=arc[F->order[F->begin[i]+t-1]][j];
            offset+=(W(a.gain)*500000-W(a.risk)*h)*capB;
          }
          offset-=W(h)*500000*total*job[j].fee;total+=job[j].tok;
       }
    }
    W maxv=F->NEG;double optimum=-1;
    Seq p(n);iota(p.begin(),p.end(),0);
    do{
      ++all;auto a=eval(p);if(a.bill==INF)continue;
      int rank[10];for(int i=0;i<n;i++)rank[p[i]]=i;
      bool ok=true;for(int i=0;i<n;i++)for(int j=0;j<n;j++)
        if((before[i][j]&&rank[i]>=rank[j])||(join[i][j]&&rank[i]+1!=rank[j]))ok=false;
      if(!ok)continue;
      ++allowed;maxv=max(maxv,(W(a.arcs.gain)*500000-W(a.arcs.risk)*h)*capB-W(h)*500000*(a.bill-fixedBill));
      if(a.bill<=capB){++legal;optimum=max(optimum,F->score(a));}
    }while(next_permutation(p.begin(),p.end()));
    assert(maxv==F->top+offset);
    double achieved=F->score(eval(F->route));
    assert(achieved>=0&&achieved<=optimum+1.e-9);
    hits+=abs(achieved-optimum)<1.e-10;++complete;
  }
  cout<<"cases="<<complete<<" pair_cross_checks="<<paircount<<" permutations="<<all<<" allowed="<<allowed<<" within_budget="<<legal<<" nonlinear_hits="<<hits<<" exact_tangent_errors=0\n";
}
