#include "proof.hpp"
using namespace orientation;
int main(int argc,char**argv){
 int tests=argc>1?atoi(argv[1]):280;
 mt19937 z(9879235);
 L perms=0,feasible=0,steps=0,events=0,gain=0,equal=0,equalFlow=0,found[3]{};
 for(int t=0;t<tests;t++){
    n=2+t%7;
    Seq seq;fixedBill=0;
    for(int i=0;i<n;i++){
       preds[i].reset();succs[i].reset();seq.push_back(i);
       job[i]={L(z()%50001),L(z()%10000+1)};
       if(t%9==2)job[i].tok=3*job[i].fee;
       if(t%7==3)job[i].tok=0;
       Lo[i]=t%2?z()%(i+1):0;Hi[i]=t%2?i+z()%(n-i):n-1;
       fixedBill+=job[i].tok*100+job[i].fee*1000;
       for(int j=0;j<i;j++)if((t%5)&&z()%4==0)preds[i][j]=1,preds[i]|=preds[j],Lo[i]=max(Lo[i],Lo[j]+1);
    }
    for(int i=n-1;i>=0;i--)for(int j=0;j<i;j++)if(preds[i][j])succs[j][i]=1,Hi[j]=min(Hi[j],Hi[i]-1);
    auto q=make_unique<Quote>();q->setup();q->directions();
    L opt=INF;
    do{
       ++perms;L cost=eval(seq).bill;if(cost==INF)continue;
       ++feasible;opt=min(opt,cost);Quote::State s;s.start(*q);
       for(int i=0;i<n;i++){
           int x=seq[i];assert((q->past[x]&~s.seen).none());s.take(*q,x);++steps;
           assert(s.value<=2*cost);
           for(int j=i+1;j<n;j++)assert(q->base+q->forced[x][seq[j]]<=2*cost),++events;
       }
       assert(s.value==2*cost);
    }while(next_permutation(seq.begin(),seq.end()));
    gain+=q->gain>0;equal+=2*opt==q->base;equalFlow+=q->gain>0&&2*opt==q->base;
    for(int mode=0;mode<2;mode++){
       auto solver=make_unique<Proof>();solver->end=1e12;solver->run(mode);
       assert(solver->complete&&solver->best==opt&&eval(solver->answer).bill==opt);
    }
    for(int i=0;i<3;i++){auto p=q->construct(i);assert(eval(p).bill<INF);found[i]+=eval(p).bill==opt;}
 }
 cout<<"{\"cases\":"<<tests<<",\"permutations\":"<<perms<<",\"feasible\":"<<feasible<<",\"prefixes\":"<<steps<<",\"events\":"<<events
 <<",\"gain\":"<<gain<<",\"exact\":"<<equal<<",\"up_to_exact\":"<<equalFlow<<",\"smith\":"<<found[0]<<",\"votes\":"<<found[1]<<",\"debit\":"<<found[2]<<"}\n";
}
