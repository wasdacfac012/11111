#include "group_budget_extrema.hpp"
#include <bits/stdc++.h>
using namespace std;using namespace group_budget;
int main(){mt19937 rng(20261229);long long perms=0,classes=0,creditChecks=0,infeasible=0,positive=0;for(int n=2;n<=8;n++)for(int it=0;it<100;it++){
 vector<int>w(n);iota(w.begin(),w.end(),0);shuffle(w.begin(),w.end(),rng);vector<L>o(n),p(n);for(int i=0;i<n;i++){o[i]=rng()%50001;p[i]=rng()%10000+1;if(it%5==0)o[i]=p[i];if(it%7==0)o[i]=0;}
 L fixed=rng()%1000000000;auto r=build(w,o,p,fixed);auto eval=[&](const vector<int>&x){L z=fixed,mass=0;for(int i:x){z+=mass*p[i];mass+=o[i];}return z;};
 L B=eval(w)+(rng()%2?L(rng()%1000000000):-L(rng()%100000000));B=max(1LL,B);L mu=1000000*(1+rng()%8);for(int t=1;t<=n;t++){
 vector<int>pref(w.begin(),w.begin()+t);sort(pref.begin(),pref.end());vector<L>mi(n,LLONG_MAX),ma(n);do{vector<int>x=pref;x.insert(x.end(),w.begin()+t,w.end());L c=eval(x);mi[pref.back()]=min(mi[pref.back()],c);ma[pref.back()]=max(ma[pref.back()],c);perms++;
  auto q=cut(r.at(t,pref.back()),B,mu);if(c<=B){if(q.infeasible)throw logic_error("false budget rejection");Z numerator=Z(10000)*(mu-1000000)*(B-c);if(Z(q.extra)*B>numerator)throw logic_error("unsafe credit");creditChecks++;}
 }while(next_permutation(pref.begin(),pref.end()));
 for(int s=0;s<t;s++){int i=w[s];auto z=r.at(t,i);if(z.lo!=mi[i]||z.hi!=ma[i])throw logic_error("extremum mismatch");auto q=cut(z,B,mu);if(q.infeasible!=(mi[i]>B))throw logic_error("wrong budget rejection");infeasible+=q.infeasible;positive+=q.extra>0;classes++;}
 }
 }cout<<"cases 700 permutations "<<perms<<" endpoint_classes "<<classes<<" credit_safety "<<creditChecks<<" budget_infeasible "<<infeasible<<" positive_credit "<<positive<<" errors 0\n";}
