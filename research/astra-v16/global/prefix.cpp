#define PROJECT_CORE
#include "cold.cpp"
#include "network.hpp"
using namespace routing;
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 Seq path[3];for(int j=1;j<=2;j++){ifstream f(argv[j]);path[j].resize(n);for(int&x:path[j]){f>>x;--x;}assert(eval(path[j]).bill<=capB);}
 auto init=make_unique<Guide>();init->fit();auto d=make_unique<network::Solver>();
 double high=-1;
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double b:{.40,1.}){
   auto q=init->extract(mu,b);double z=d->points(eval(q));if(z>high){path[0]=q;high=z;}
 }
 d->slots();d->dynamic=d->noPrune=true;
 int H=Q+eval(path[2]).arcs.gain;
 cout<<"route,model,t,part,x,bill,excess,gain,risk,loss,alt,blocked_pre,blocked_window,blocked_budget,alt_delta,best_delta,best_task,best_bill,valid_moves,neglect_pre,neglect_window,neglect_budget\n";
 cout<<setprecision(12);
 for(int kind=0;kind<3;kind++){
    d->clear(path[2]);d->joint=d->charged=(kind==2);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
       if(kind){
          if(i==n){if(Lo[j]>0)continue;}
          else if(j==n){if(Hi[i]<n-1)continue;}
          else if(preds[i][j]||Lo[i]>=Hi[j]||Hi[i]+1<Lo[j]||(succs[i]&preds[j]).any())continue;
       }
       d->insert(i,j);
    }
    d->assign();
    for(int z=0;z<3;z++){
       auto&p=path[z];auto ref=eval(p);double score=d->points(ref);
       int pos[Max],req[Max];I64 tok=0;
       for(int i=0;i<n;i++)pos[p[i]]=i;
       for(int x=0;x<n;x++){req[x]=-1;for(int y:pre[x])req[x]=max(req[x],pos[y]);}
       d->initialize();int u=n;
       for(int t=0;t<n;t++){
          int x=p[t],y=d->mateCol[u];double gap=0;
          assert(d->force(u,x,gap));d->to[u]=x;d->from[x]=u;
          int vcount=0,bestid=-1;I64 bestbill=0;
          bool pb=y==n,wb=false,bb=false;
          double alt=0,best=0,skipPre=0,skipWin=0,skipBill=0;
          I64 O=0,P=0;bool room=true;
          for(int j=t+1;j<n;j++){
             int b=p[j],w=p[j-1],v=j+1<n?p[j+1]:n;
             O+=job[w].tok;P+=job[w].fee;room&=Hi[w]>=j;
             I64 diff=job[b].tok*P-job[b].fee*O;
             Link e=arc[u][b]+arc[b][x]+arc[w][v]-arc[u][x]-arc[w][b]-arc[b][v];
             bool badP=req[b]>=t,badW=!room||Lo[b]>t,badB=ref.bill+diff>capB;
             double delta=100.*(Q+ref.arcs.gain+e.gain)/(Q+100000*(n-1))*exp(-(ref.bill+diff)*invB-(ref.arcs.risk+e.risk)/500000.)-score;
             if(y==b){pb=badP;wb=badW;bb=badB;if(!pb&&!wb&&!bb)alt=delta;}
             if(!badW&&!badB)skipPre=max(skipPre,delta);
             if(!badP&&!badB)skipWin=max(skipWin,delta);
             if(!badP&&!badW)skipBill=max(skipBill,delta);
             if(!badP&&!badW&&!badB){
                vcount++;if(delta>best)best=delta,bestid=b,bestbill=diff;
             }
          }
          if(bestid>=0){
             Seq q=p;rotate(q.begin()+t,q.begin()+pos[bestid],q.begin()+pos[bestid]+1);
             auto w=eval(q);assert(w.bill==ref.bill+bestbill&&abs(d->points(w)-score-best)<1.e-8);
          }
          cout<<z<<","<<kind<<","<<t<<","<<t*5/n<<","<<x<<","<<tok*job[x].fee<<","<<d->unit(x,tok)<<","<<arc[u][x].gain<<","<<arc[u][x].risk<<","<<-gap<<","<<y<<","<<pb<<","<<wb<<","<<bb<<","<<alt<<","<<best<<","<<bestid<<","<<bestbill<<","<<vcount<<","<<skipPre<<","<<skipWin<<","<<skipBill<<"\n";
          tok+=job[x].tok;u=x;
       }
       d->rollback(0);
    }
 }
}
