// Offline root-certificate exporter. No solver result is emitted.
#include "../phase12/rank_primal_model.hpp"
using namespace routing;
using namespace astra_primal;
template<class Model> int save(const Model&m,const string&path){
 ofstream f(path,ios::binary);int32_t nn=n;
 f.write(reinterpret_cast<const char*>(&nn),sizeof(nn));
 f.write(reinterpret_cast<const char*>(m.arcMatrix->w.data()),m.arcMatrix->w.size()*sizeof(I64));
 f.write(reinterpret_cast<const char*>(m.slotMatrix->w.data()),m.slotMatrix->w.size()*sizeof(I64));
 if(!f)return 6;
 cout<<setprecision(16)<<n<<" "<<m.arcInit.score+m.slotInit.score<<" "<<m.ubScore(m.arcInit.score+m.slotInit.score)<<" "<<T<<" "<<sec()<<"\n";
 return 0;
}
int main(int argc,char**argv){
 if(argc<4)return 2;
 AstraTextReader r;if(!r.load()||!r.finish()||n<2)return 2;
 try{
  vector<int>w(n);ifstream in(argv[1]);for(int&i:w){in>>i;--i;}if(!in||eval(w).bill>capB)return 3;
  initPairCost();L mu=rootLower*100>=capB*97?8*M:rootLower*100>=capB*90?3*M:M;
  int mode=atoi(argv[2]);
  if(mode==0){JointModel m;if(!m.build(w,mu,1.5,8))return 4;return save(m,argv[3]);}
  if(mode==1){RankJointModel m;if(!m.build(w,mu,1.5,8))return 4;return save(m,argv[3]);}
  RankJointModel m;if(!m.buildCombined(w,mu,1.85,8))return 4;return save(m,argv[3]);
 }catch(const exception&e){cerr<<e.what()<<"\n";return 5;}
}
