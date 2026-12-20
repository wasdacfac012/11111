// Exact supported-path penalties for the gap automaton, used as a proposal
// order only. The incumbent is still checked at full nonlinear score.
namespace gap_profile {
using namespace routing;
bool apply(const Seq&q,Seq out[],Seq in[],double mu,double stop,Seq&candidate){
   auto m=make_unique<carry::Model>();
   m->prepare(q,false,3,mu);
   auto alt=m->solve(2,stop);if(alt.empty())return false;
   candidate=alt;
   if(!m->profile(2,stop))return false;
   for(int i=0;i<n;i++)for(bool backward:{false,true}){
      auto&v=backward?in[i]:out[i];if(v.size()<2)continue;
      vector<pair<double,int>> key;
      for(int j=0;j<n;j++)if(i!=j){
         auto f=backward?m->force[j][i]:m->force[i][j];
         if(f> -1.e70)key.emplace_back(-f,j);
      }
      size_t take=min<size_t>(6,key.size());partial_sort(key.begin(),key.begin()+take,key.end());
      Seq z;auto add=[&](int j){if(z.size()<v.size()&&find(z.begin(),z.end(),j)==z.end())z.push_back(j);};
      for(size_t r=0;r<v.size();r++){
         add(v[r]);if(r<take)add(key[r].second);
      }
      v=move(z);
   }
   return true;
}
}
