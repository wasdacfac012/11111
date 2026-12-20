from pathlib import Path
s=Path('flatstrong.cpp').read_text().split('int main(int argc')[0]
s=s.replace(' L root,bill,base,record,witness;',' L root,bill,base,record,witness; L row[Max],col[Max];')
s=s.replace('   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){\n      allowed','   for(int i=0;i<=n;i++){row[i]=-ap->u[i];col[i]=-ap->v[i];}\n   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){\n      allowed')
s=s.replace('void build(const char*fname,int keep,int stride)','void build(const Seq&seed,int keep,int stride)')
s=s[:s.index('   ref.resize(n);')]+'''   ref=seed;
'''+s[s.index('   auto y=eval(ref)'):]
s=s.replace('H=Q+y.arcs.gain;','H=Q+89000*(n-1);')
s=s.replace('   for(int t=1;t<n;t++)st.insert({ref[t-1],ref[t]});','''   for(int t=1;t<n;t++)st.insert({ref[t-1],ref[t]});
   ensure(1LL*st.size()*n<=5200000LL,"sparse workspace cap");''')
old=Path('../../old/Astra_V11.cpp').read_text().split('#if ASTRA_PART == 1\n',1)[1].split('\n#elif ASTRA_PART == 2')[0]
old=old[old.index('namespace routing {'):]
main=old[old.index('int main('):]
old=old[:old.index('int main(')]
old=old.replace('    void prepareFlow(){','''    timed::Flow *rankflow=nullptr;
    void projected(){
       auto& g=*rankflow;
       double v=g.H*.001;
       tau=v*g.tempo;
       for(int i=0;i<=n;i++){
           fill_n(pairmass[i],n+1,0);fill_n(pairT[i],n+1,0);
           outflow[i].clear();inflow[i].clear();
           startFlow.out[i]=startFlow.in[i]=eps;
       }
       if(!flowReady){
          for(int i=0;i<=10000;i++)logTab[i]=log(max(.0001,1.-i*.0001));
          flowReady=true;
       }
       for(int i=0;i<n;i++){
          price[i]=v*(-g.x[i]-(g.row[i]+g.col[i])/routing_scale());
          double rem=0;
          for(int t=hi[i];t>=lo[i];--t){
             int h=rev?n-1-t:t;
             rem+=g.P[h][i];
             late[t][i]=slope*tau*log(max(1e-7,min(1.,rem)));
             double local=rev?g.F[h][i]:(g.C[h][i]>1e-180?g.P[h][i]/g.C[h][i]:0);
             u[t][i]=tau*log(max(1e-40,local))-v*(rev?g.row[i]:g.col[i])/routing_scale();
          }
          late[n][i]=0;
       }
       auto put=[&](int i,int j,double w){if(rev)swap(i,j);pairmass[i][j]+=w;};
       for(int i:g.active[0])put(n,i,g.P[0][i]);
       for(int i:g.active[n-1])put(i,n,g.P[n-1][i]);
       for(int t=1;t<n;t++)for(const auto &e:g.pairs[t]){
          if(g.C[t][e.j]>1e-180)put(e.i,e.j,g.F[t-1][e.i]*e.w*g.P[t][e.j]/g.C[t][e.j]);
       }
       for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
           float w=pairmass[i][j];
           if(w<minimum){pairmass[i][j]=0;continue;}
           pairT[j][i]=w;outflow[i].push_back({j,w});inflow[j].push_back({i,w});
           startFlow.out[i]+=w;startFlow.in[j]+=w;
       }
       startFlow.value=0;
       r0.clear();r0.push_back(startFlow);
    }
    void prepareFlow(){
       if(rankflow){projected();return;}
'''.replace('routing_scale()','::routing::Scale'))
s+='\nnamespace legacy {\n'+old+'\n}\n'
entry='''
int main(int argc,char**argv){
 using namespace legacy::slots;
 const double deadline=argc>1?clamp(atof(argv[1]),.05,4.05):4.05;
 state=argc>2?strtoull(argv[2],nullptr,10):15076213;
 if(!state)state=4176523;
 limit=deadline;
 AstraTextReader read;
 if(!read.load()||!read.finish()||!flat)return 2;
 if(!legacy::globalpath::edf())return 3;
 namespace q=::routing;
 q::Q=Q;q::n=n;q::fixedBill=fixedBill;q::capB=capB;q::flat=flat;
 for(int i=0;i<n;i++){
    q::job[i]={job[i].tok,job[i].fee};
    q::Lo[i]=Lo[i];q::Hi[i]=Hi[i];q::pre[i]=pre[i];q::post[i]=post[i];q::preds[i]=preds[i];q::succs[i]=succs[i];
    for(int j=0;j<n;j++)q::arc[i][j]={arc[i][j].gain,arc[i][j].risk};
 }
 auto d=make_unique<Wave>();double previous=0,lastWidth=0;
 try{
   auto g=make_unique<timed::Flow>();g->build(ans,9,10);
   d->rankflow=g.get();
   for(double t:{.065,.036}){
     if(sec()>deadline*.50)break;
     g->fit(68,t,deadline*.54); ::routing::VD gradient;g->objective(g->x,gradient);
     for(int rev:{0,1}){
       if(sec()>deadline-.08)break;
       d->init(rev,g->H);
       d->eps=.012;d->minimum=.003;d->calibrate=.72;
       d->elastic=.86;d->mix=.5;d->influence=1.3;d->slope=.5;d->adap=0;
       int width=int(830.0*min(2.,pow(430./max(100,n),1.1)));
       double begin=sec();bool ok=d->run(width,14,deadline-.02);
       cerr<<"projected "<<rev<<" "<<ok<<" nstage "<<d->stage<<" elapsed "<<sec()-begin<<" pts "<<d->pts(bestSol)<<'\\n';
     }
   }
   d->rankflow=nullptr;
 }catch(exception&e){cerr<<"projection skipped: "<<e.what()<<'\\n';}
 return writeBest()?0:1;
}
'''
s+=entry
Path('flow_primal.cpp').write_text(s)
