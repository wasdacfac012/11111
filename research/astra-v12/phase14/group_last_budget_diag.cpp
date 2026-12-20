// Same-root A/B diagnostics. One identical AP scan; log t and endpoint-level certificate gains.
#define LAST_AP_NOMAIN
#include "group_last_ap.cpp"
struct Snap{Input in;I cutoff;vector<I>suffixExtra,bridge;bool read(string path){if(!in.read(path))return false;ifstream f(path,ios::binary);f.seekg(4+8*(in.A.size()+in.D.size())+4*in.n);f.read((char*)&cutoff,8);suffixExtra.resize(in.n+1);bridge.resize((in.n+1)*in.n);f.read((char*)suffixExtra.data(),suffixExtra.size()*8);f.read((char*)bridge.data(),bridge.size()*8);return bool(f);}};
int main(int argc,char**argv){if(argc!=3)return 2;Snap a,b;if(!a.read(argv[1])||!b.read(argv[2]))return 3;
 if(a.in.n!=b.in.n||a.in.A!=b.in.A||a.in.D!=b.in.D||a.in.witness!=b.in.witness||a.cutoff!=b.cutoff||a.suffixExtra!=b.suffixExtra)throw logic_error("not same root");
 auto &in=a.in;int n=in.n;const auto &w=in.witness;GrowingMin ar(n+1),sl(n);auto row=[&](int i){return i==1?n:(int)w[i-2];};auto col=[&](int j){return j==n+1?n:(int)w[j-1];};
 for(int i=1;i<=n+1;i++)for(int j=1;j<=n+1;j++)ar.at(i,j)=normalize(in.a(row(i),col(j)));
 for(int i=1;i<=n;i++)for(int t=1;t<=n;t++)sl.at(i,t)=normalize(in.d(w[i-1],t-1));
 vector<I>suf(n+1);for(int t=n-1;t>=0;t--)suf[t]=suf[t+1]+in.d(w[t],t)+in.a(w[t],t+1<n?w[t+1]:n);
 if(!ar.grow())throw logic_error("initial forbidden");
 long long total=0,oldEp=0,newEp=0,oldT=0,newT=0,improvT=0,finite=0,incEp=0,newInf=0,newCredit=0,incInf=0;I maxCredit=0,maxTDelta=0;auto start=chrono::steady_clock::now();
 cout<<"t,old_loss,new_loss,old_t_prune,new_t_prune,endpoints,ap_finite,old_ep_prune,new_ep_prune,new_ep_budget_infeasible,new_ep_credit_prune,ep_stronger\n";
 for(int t=1;t<=n;t++){if(!ar.grow()||!sl.grow())throw logic_error("bad AP");auto af=ar.forceColumn(t+1);I base=sl.minval+suf[t]+a.suffixExtra[t];I lo=INF,hi=INF;long long oc=0,nc=0,fc=0,bi=0,cr=0,ic=0;
  for(int i=2;i<=t;i++){int task=w[i-2];I oldB=a.bridge[t*n+task],newB=b.bridge[t*n+task];if(newB<oldB)throw logic_error("negative budget tightening");I x=af[i]==INF||oldB==INF?INF:af[i]+oldB+base;I y=af[i]==INF||newB==INF?INF:af[i]+newB+base;if(y<x)throw logic_error("class weakened");lo=min(lo,x);hi=min(hi,y);fc+=x<INF;ic+=y>x;oc+=x>=a.cutoff;nc+=y>=a.cutoff;if(x<a.cutoff&&y>=a.cutoff){if(newB==INF)bi++;else cr++;}if(x<INF&&y==INF)incInf++;if(newB!=INF)maxCredit=max(maxCredit,newB-oldB);}
  total+=t-1;finite+=fc;incEp+=ic;oldEp+=oc;newEp+=nc;newInf+=bi;newCredit+=cr;bool op=lo>=a.cutoff,np=hi>=a.cutoff;oldT+=op;newT+=np;improvT+=hi>lo;if(lo<INF&&hi<INF)maxTDelta=max(maxTDelta,hi-lo);
  cout<<t<<","<<lo<<","<<hi<<","<<op<<","<<np<<","<<t-1<<","<<fc<<","<<oc<<","<<nc<<","<<bi<<","<<cr<<","<<ic<<"\n";
 }
 cerr<<"n "<<n<<" total_ep "<<total<<" finite_ep "<<finite<<" old_ep "<<oldEp<<" new_ep "<<newEp<<" new_ep_budget_infeas "<<newInf<<" new_ep_credit "<<newCredit<<" ep_stronger "<<incEp<<" ep_new_inf "<<incInf<<" old_t "<<oldT<<" new_t "<<newT<<" t_stronger "<<improvT<<" max_credit "<<maxCredit<<" max_t_delta "<<maxTDelta<<" sec "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"\n";
}
