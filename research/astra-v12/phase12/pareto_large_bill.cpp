#define main astra_joint_old_main
#include "../old/AstraJoint.cpp"
#undef main
#include "pareto_star_budget.hpp"
using namespace std;
int main(int argc,char**argv){
 using namespace routing;
 using astra_pareto::DynamicPrefixBill;
 using astra_pareto::PrefixBill;
 AstraTextReader read;
 if(argc!=2||!read.load()||!read.finish())return 2;
 ifstream wf(argv[1]);Seq path(n);
 for(int &j:path){if(!(wf>>j)||j<1||j>n)return 3;--j;}
 auto witness=eval(path);if(witness.bill>capB)return 4;
 vector<astra_pareto::L> o(n),p(n);
 vector<int> lo(n),hi(n);
 vector<vector<unsigned char>> prec(n,vector<unsigned char>(n)),ord=prec;
 for(int i=0;i<n;++i){
   o[i]=job[i].tok;p[i]=job[i].fee;lo[i]=Lo[i];hi[i]=Hi[i];
   for(int j=0;j<n;++j){
     prec[i][j]=preds[j][i];
     ord[i][j]=i!=j&&(prec[i][j]||Hi[i]<=Lo[j]);
   }
 }
 DynamicPrefixBill d(o,p,fixedBill,lo,hi,prec);
 PrefixBill b(o,p,fixedBill,ord);
 cout<<"n,depth,budget,witness_cost,static,dynamic,star_row,star_row_column\n";
 for(int t=0;t<=n;++t){
   if(t==0||t==n/4||t==n/2||t==3*n/4||t==n-1||t==n){
       auto s=astra_pareto::star_budget(d);
       if(!s.feasible||b.lower>d.lower||d.lower>s.row||s.row>s.row_column||s.row_column>witness.bill)return 5;
       cout<<n<<","<<t<<","<<capB<<","<<witness.bill<<","<<b.lower<<","<<d.lower<<","<<s.row<<","<<s.row_column<<"\n";
   }
   if(t<n){b.take(path[t]);if(!d.take(path[t]))return 6;}
 }
}
