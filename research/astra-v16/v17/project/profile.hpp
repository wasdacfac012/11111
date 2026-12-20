namespace control {
using namespace ::routing;
enum class Family { Forced, Small, Window, Equal, Open, Chains, Tight, General };
const char *name(Family f) {
 switch(f){
  case Family::Forced:return "forced";
  case Family::Small:return "small";
  case Family::Window:return "windows";
  case Family::Equal:return "equal_cost";
  case Family::Open:return "full_window";
  case Family::Chains:return "chains";
  case Family::Tight:return "tight_budget";
  default:return "general";
 }
}
struct Profile {
 int width=0,peak=0,paths=0;
 I64 smith=0,upperBill=0;
 double span=0;
 Family family=Family::General;
 bool locked=true;
 void inspect() {
    astra_chain::cover();width=astra_chain::k;
    smith=upperBill=fixedBill;
    int delta[Max+1]={};
    for(int i=0;i<n;++i){
       ++delta[Lo[i]];--delta[Hi[i]+1];
       span+=Hi[i]-Lo[i]+1;
       locked&=(Lo[i]==Hi[i]);
       for(int j=0;j<i;++j){
          I64 ij=job[i].tok*job[j].fee,ji=job[j].tok*job[i].fee;
          smith+=min(ij,ji);
          upperBill+=preds[j][i]||Hi[i]<=Lo[j]?ij:preds[i][j]||Hi[j]<=Lo[i]?ji:max(ij,ji);
       }
    }
    for(int t=0,z=0;t<n;t++)peak=max(peak,z+=delta[t]);
    span/=double(n)*n;
    if(locked||width==1){family=Family::Forced;return;}
    if(n<=18){family=Family::Small;return;}
    if(n>64&&width>16&&peak<=64&&upperBill<=capB){family=Family::Window;return;}
    if(flat){family=Family::Equal;return;}
    if(freeRun){family=Family::Open;return;}
    if(edges&&width<=16&&n>=100&&span>.28&&smith<.976*capB){
       chains_engine::routing::transport::Cover c;
       if(c.build()){paths=c.m;family=Family::Chains;return;}
    }
    if(edges&&smith>=.996*capB&&peak>64)family=Family::Tight;
 }
};
}
