#include "closure.hpp"
#include "../../rotation/weighted.hpp"
using namespace orientation;
Seq minimumPath(const weighted::Model&m){
 vector<L> v(m.nodes.size(),INF);vector<int> move(m.nodes.size(),-1);
 for(int i=int(v.size())-1;i>=0;i--){
    auto &node=m.nodes[i];
    if(int(node.used.count())==n)v[i]=0;
    for(int j=node.from;j<node.to;j++){
       auto &e=m.edges[j];L cost=e.cost+v[e.to];
       if(cost<v[i])v[i]=cost,move[i]=j;
    }
 }
 Seq path;
 for(int i=0;move[i]>=0;){auto &e=m.edges[move[i]];path.push_back(e.job);i=e.to;}
 assert(eval(path).bill==v[0]+fixedBill);
 return path;
}
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 auto q=make_unique<Quote>(); bool lift=argc<2||atoi(argv[1]);
 q->setup(lift);if(lift)q->directions();
 auto m=make_unique<weighted::Model>();m->end=3.83;
 m->base=q->construct(0);
 if(lift)for(int i=1;i<=2;i++){
    Seq p=q->construct(i);if(eval(p).bill<eval(m->base).bill)m->base=p;
 }
 m->accept(m->base);
 if(!lift)m->prices();
 else{
    m->smithLower=(q->base+1)/2;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
       int x=m->base[i],y=m->base[j];
       m->forced[x][y]=m->forced[y][x]=q->forced[y][x];
    }
 }
 cerr<<"smith="<<q->smith/2<<" lb2="<<q->base<<" gain2="<<q->gain<<" links="<<q->links<<" active="<<q->active<<" construct="<<eval(m->base).bill<<" init="<<sec();
 L best=eval(m->base).bill;bool done=false;
 try{
    m->prepare(500000);m->graph();
    auto p=minimumPath(*m);m->accept(p);best=eval(p).bill;
    if(!m->answer.empty()){
       m->H=max(1,Q+eval(m->answer).arcs.gain);
       m->bundle();done=true;
    }
 }catch(const weighted::Stop&){}
 cerr<<" nodes="<<m->nodes.size()<<" edges="<<m->edges.size()<<" price="<<m->price<<" passes="<<m->passes
     <<" best="<<best<<" budget="<<capB<<" proof="<<(2*best==q->base)<<" finished="<<done<<" sec="<<sec()<<"\n";
 if(m->answer.empty())return 3;
 for(int x:m->answer)cout<<x+1<<' ';cout<<'\n';
}
