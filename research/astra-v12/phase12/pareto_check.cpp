#include "pareto_envelope.hpp"
#include "pareto_dynamic_bill.hpp"
#include "pareto_star_budget.hpp"
#include <bits/stdc++.h>
using namespace std;
using namespace astra_pareto;
struct Instance{
 int n,Q; L budget,fixed;
 vector<L> out,fee;
 vector<vector<int>> g,r;
 vector<int> lo,hi,pre;
 vector<vector<unsigned char>> forced;
 int full()const{return (1<<n)-1;}
 bool allowed(int mask,int j)const{
   int t=__builtin_popcount((unsigned)mask);
   return !(mask>>j&1)&&!(pre[j]&~mask)&&t>=lo[j]&&t<=hi[j];
 }
 L bill(const vector<int>& perm)const{
   L c=fixed,o=0;
   for(int j:perm){c+=o*fee[j];o+=out[j];}
   return c;
 }
 Suffix suffix(int mask,int last)const{
   Suffix s;
   L o=0,p=0;
   for(int j=0;j<n;++j)if(mask>>j&1)o+=out[j];else p+=fee[j];
   s.min_cost=s.max_cost=o*p;
   for(int j=0;j<n;++j)if(!(mask>>j&1)){
      int gglo=INT_MAX,gghi=0;
      if(last<0)gglo=0;
      else gglo=gghi=g[last][j];
      for(int i=0;i<n;++i)if(i!=j&&!(mask>>i&1)){
         gglo=min(gglo,g[i][j]);gghi=max(gghi,g[i][j]);
      }
      s.min_gain+=gglo;s.max_gain+=gghi;
      for(int i=0;i<j;++i)if(!(mask>>i&1)){
        L a=out[i]*fee[j],b=out[j]*fee[i];
        if(forced[i][j])s.min_cost+=a,s.max_cost+=a;
        else if(forced[j][i])s.min_cost+=b,s.max_cost+=b;
        else s.min_cost+=min(a,b),s.max_cost+=max(a,b);
      }
   }
   return s;
 }
};
struct Stats{
 uint64_t added=0,expanded=0,cheap_reject=0,pair_reject=0,union_reject=0,peak_labels=0,budget_reject=0;
 void sum(const Stats&o){added+=o.added;expanded+=o.expanded;cheap_reject+=o.cheap_reject;pair_reject+=o.pair_reject;union_reject+=o.union_reject;peak_labels=max(peak_labels,o.peak_labels);budget_reject+=o.budget_reject;}
};
long double value(L x,L c,L r,L b){return x*expl(-(long double)c/b-(long double)r/risk_scale);}
uint64_t perms_seen=0,feasible_seen=0,edf_checks=0,bill_checks=0, dynamic_checks=0, dynamic_tighter=0,dynamic_reject=0,dynamic_undo_checks=0, star_tighter=0,star_reject=0,star_rc_tighter=0,star_rc_reject=0;
vector<int> path;
long double brute(const Instance&a,int mask=0,int last=-1,L x=-1,L c=0,L r=0,L o=0){
 if(!mask)x=a.Q,c=a.fixed;
 if(mask==a.full()){
   ++perms_seen;
   if(c>a.budget)return -1;
   ++feasible_seen;
   if(feasible_seen%117==0){
     PrefixBill pb(a.out,a.fee,a.fixed,a.forced);
     L prefix=a.fixed,load=0;int pm=0,pl=-1;
     for(int j:path){
       Suffix s=a.suffix(pm,pl);
       assert(pb.lower==prefix+s.min_cost&&pb.upper==prefix+s.max_cost);
       assert(pb.lower<=c&&pb.upper>=c);
       pb.take(j);prefix+=load*a.fee[j];load+=a.out[j];pm|=1<<j;pl=j;++bill_checks;
     }
     assert(pb.lower==c&&pb.upper==c);
   }
   return value(x,c,r,a.budget);
 }
 long double ans=-1;
 for(int j=0;j<a.n;++j)if(a.allowed(mask,j)){
   path.push_back(j);
   ans=max(ans,brute(a,mask|1<<j,j,x+(last<0?0:a.g[last][j]),c+o*a.fee[j],r+(last<0?0:a.r[last][j]),o+a.out[j]));
   path.pop_back();
 }
 return ans;
}
bool edf(const Instance&a,int mask){
 for(int t=__builtin_popcount((unsigned)mask);t<a.n;++t){
   int j=-1;
   for(int h=0;h<a.n;++h)if(!(mask>>h&1)&&a.lo[h]<=t&&(j<0||a.hi[h]<a.hi[j]))j=h;
   if(j<0||a.hi[j]<t)return false;
   if(a.pre[j]&~mask)return false;
   mask|=1<<j;
 }
 return true;
}
void edf_test(const Instance&a){
 int full=a.full();
 vector<char> reach(full+1),finish(full+1);
 reach[0]=1;
 for(int mask=0;mask<=full;++mask)if(reach[mask])for(int j=0;j<a.n;++j)if(a.allowed(mask,j))reach[mask|1<<j]=1;
 finish[full]=1;
 for(int mask=full-1;mask>=0;--mask)for(int j=0;j<a.n;++j)if(a.allowed(mask,j)&&finish[mask|1<<j])finish[mask]=1;
 for(int mask=0;mask<=full;++mask)if(reach[mask]){
   ++edf_checks;assert(edf(a,mask)==bool(finish[mask]));
 }
}
void dynamic_test(const Instance&a){
 int full=a.full(),n=a.n;
 const L inf=1LL<<60;
 vector<L> minc(full+1,inf),maxc(full+1,-inf),outsum(full+1);
 for(int m=1;m<=full;++m){int j=__builtin_ctz((unsigned)m);outsum[m]=outsum[m^(1<<j)]+a.out[j];}
 minc[full]=maxc[full]=0;
 for(int m=full-1;m>=0;--m)for(int j=0;j<n;++j)if(a.allowed(m,j)&&minc[m|1<<j]!=inf){
    minc[m]=min(minc[m],outsum[m]*a.fee[j]+minc[m|1<<j]);
    maxc[m]=max(maxc[m],outsum[m]*a.fee[j]+maxc[m|1<<j]);
 }
 vector<vector<unsigned char>> prec(n,vector<unsigned char>(n));
 for(int i=0;i<n;++i)for(int j=0;j<n;++j)prec[i][j]=a.pre[j]>>i&1;
 DynamicPrefixBill d(a.out,a.fee,a.fixed,a.lo,a.hi,prec);
 vector<char> seen(full+1);
 function<void(int,int)> dfs=[&](int m,int last){
    if(seen[m])return;
    seen[m]=1;
    ++dynamic_checks;
    auto s=a.suffix(m,last);
    if(minc[m]!=inf){
       assert(d.valid);
       assert(d.lower<=d.prefix_cost+minc[m]);
       assert(d.upper>=d.prefix_cost+maxc[m]);
       assert(d.lower>=d.prefix_cost+s.min_cost);
       assert(d.upper<=d.prefix_cost+s.max_cost);
       if(d.lower>d.prefix_cost+s.min_cost)++dynamic_tighter;
       auto star=star_budget(d);assert(star.feasible&&star.row>=d.lower&&star.row_column>=star.row);
       assert(star.row_column<=d.prefix_cost+minc[m]);
       if(star.row>d.lower)++star_tighter;
       if(star.row_column>star.row)++star_rc_tighter;
       if(d.lower<=a.budget&&star.row>a.budget)++star_reject;
       if(star.row<=a.budget&&star.row_column>a.budget)++star_rc_reject;
       if(d.prefix_cost+s.min_cost<=a.budget&&d.lower>a.budget)++dynamic_reject;
    }
    if(!d.valid)return;
    for(int j=0;j<n;++j)if(a.allowed(m,j)){
       if(!d.legal_next(j)){
           assert(minc[m|1<<j]==inf);
           continue;
       }
       auto oldd=d.delta,oldu=d.max_delta;auto oldc=d.cond;auto oldmat=d.orient;
       L lb=d.lower,ub=d.upper,pc=d.prefix_cost;
       d.take(j);dfs(m|1<<j,j);d.undo();
       assert(d.delta==oldd&&d.max_delta==oldu&&d.cond==oldc&&d.orient==oldmat&&d.lower==lb&&d.upper==ub&&d.prefix_cost==pc);
       ++dynamic_undo_checks;
    }
 };
 dfs(0,-1);
}
long double dp(const Instance&a,int mode,Stats&st){
 const int n=a.n,full=a.full();
 vector<vector<Label>> v(size_t(full+1)*n);
 vector<L> outsum(full+1,0);
 for(int m=1;m<=full;++m){int j=__builtin_ctz((unsigned)m);outsum[m]=outsum[m^(1<<j)]+a.out[j];}
 auto insert=[&](int mask,int last,Label x){
    if(x.cost>a.budget){++st.budget_reject;return;}
    auto s=a.suffix(mask,last);
    if(I(x.cost)+s.min_cost>a.budget){++st.budget_reject;return;}
    auto &z=v[mask*n+last];
    for(const Label& l:z){
       if(old_pareto(l,x,a.budget)){++st.cheap_reject;return;}
       if(mode>=1&&pairwise(l,x,s,a.budget)){++st.pair_reject;return;}
    }
    if(mode==2&&envelope(x,z,s,a.budget)){++st.union_reject;return;}
    z.erase(remove_if(z.begin(),z.end(),[&](const Label& l){
       if(old_pareto(x,l,a.budget)){++st.cheap_reject;return true;}
       if(mode>=1&&pairwise(x,l,s,a.budget)){++st.pair_reject;return true;}
       return false;
    }),z.end());
    z.push_back(x);++st.added;st.peak_labels=max<uint64_t>(st.peak_labels,z.size());
    // For mode2: old labels can become dominated solely by the envelope
    // after insertion of x. Remove one at a time so each proof has all covers
    // available at the moment of deletion.
    if(mode==2)for(int h=0;h<(int)z.size()-1;){
       if(envelope(z[h],z,s,a.budget,h)){z.erase(z.begin()+h);++st.union_reject;}
       else ++h;
    }
 };
 // Guard before creating Label whose exp precondition excludes cost>B.
 if(a.fixed>a.budget)return -1;
 for(int j=0;j<n;++j)if(a.allowed(0,j))insert(1<<j,j,Label(a.Q,a.fixed,0,a.budget));
 long double ans=-1;
 for(int m=1;m<=full;++m)for(int last=0;last<n;++last)if(m>>last&1){
    const auto& z=v[m*n+last];
    for(auto& l:z){
       ++st.expanded;
       if(m==full){ans=max(ans,value(l.x,l.cost,l.risk,a.budget));continue;}
       for(int j=0;j<n;++j)if(a.allowed(m,j)){
          L c=l.cost+outsum[m]*a.fee[j];
          if(c>a.budget){++st.budget_reject;continue;}
          insert(m|1<<j,j,Label(l.x+a.g[last][j],c,l.risk+a.r[last][j],a.budget));
       }
    }
 }
 return ans;
}
Instance generate(mt19937_64& rng,int n,int type){
 Instance a; a.n=n;a.Q=0;a.fixed=0;
 a.out.resize(n);a.fee.resize(n);a.g.assign(n,vector<int>(n));a.r=a.g;
 a.lo.assign(n,0);a.hi.assign(n,n-1);a.pre.assign(n,0);a.forced.assign(n,vector<unsigned char>(n));
 for(int i=0;i<n;++i){
   a.Q+=rng()%100001;
   a.out[i]=rng()%50001;a.fee[i]=rng()%10000+1;
   if(type==5)a.out[i]=a.fee[i]*3; // flat/Smith equality
   a.fixed+=a.out[i]*(rng()%10000+1)+a.fee[i]*300;
   for(int j=0;j<n;++j){a.g[i][j]=rng()%100001;a.r[i][j]=(type==6?a.g[i][j]/100:rng()%1001);}
   if(type==1||type==2||type==3||type==4){
      int w=type==4?1:type==3?2:n/2;
      a.lo[i]=max(0,i-int(rng()%(w+1)));a.hi[i]=min(n-1,i+int(rng()%(w+1)));
   }
 }
 for(int j=0;j<n;++j)for(int i=0;i<j;++i){
   int chance=type==2?650:type==3?280:type==1?100:0;
   if(rng()%1000<(unsigned)chance){a.pre[j]|=1<<i;a.pre[j]|=a.pre[i];}
 }
 for(int j=0;j<n;++j)for(int i=0;i<j;++i)if(a.pre[j]>>i&1)a.lo[j]=max(a.lo[j],a.lo[i]+1);
 for(int i=n-1;i>=0;--i)for(int j=i+1;j<n;++j)if(a.pre[j]>>i&1)a.hi[i]=min(a.hi[i],a.hi[j]-1);
 for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j)
    a.forced[i][j]=(a.pre[j]>>i&1)||a.hi[i]<=a.lo[j];
 vector<int> id(n);iota(id.begin(),id.end(),0);
 L cost=a.bill(id);
 a.budget=cost+(type==7?0:cost*(rng()%301)/1000);
 return a;
}
void exp_test(mt19937_64&rng,bool dump=false){
 for(int t=0;t<4000;++t){
    L b=rng()%1000000000000000LL+1,c=rng()%(b+1),r=rng()%(risk_scale+1);
    auto e=exp_interval(c,r,b);
    long double x=expl(-(long double)c/b-(long double)r/risk_scale)*P;
    assert((long double)e.lo<=x+0.02L&&x-0.02L<=(long double)e.hi);
    if(dump)cout<<b<<","<<c<<","<<r<<","<<e.lo<<","<<e.hi<<"\n";
 }
}
void envelope_test(){
 const L b=1000000,c=100000;
 Label a(30000000,c,408145,b),m(20000000,c,296574,b),z(10000000,c,128337,b);
 Suffix s{0,30000000,0,500000};
 assert(!pairwise(a,m,s,b)&&!pairwise(z,m,s,b));
 assert(envelope(m,{a,z},s,b));
 assert(!envelope(m,{a},s,b));
 assert(!envelope(m,{z},s,b));
 // Equal objective compensated with less budget possible because
 // all suffixes fit; an overly expensive label is excluded otherwise.
 Label e(30000000,200000,0,b), f(10000000,100000,300000,b);
 assert(pairwise(e,f,s,b));
 s.max_cost=900001;assert(!pairwise(e,f,s,b));
}
void unsupported_test(){
 // Three four-task solutions from V11 documented counterexample.
 const L costs[]={279,3879,7279},xs[]={100000,150000,200000};
 long double vals[3];
 for(int i=0;i<3;++i)vals[i]=100*value(xs[i],costs[i],0,10000)/400000;
 assert(vals[1]>vals[0]&&vals[1]>vals[2]);
 assert(0.72>0.68); // contradictory scalar support inequalities
 cout<<setprecision(13)<<"unsupported example "<<vals[0]<<" "<<vals[1]<<" "<<vals[2]<<"\n";
}
int main(int argc,char**argv){
 mt19937_64 rng(2026122005ULL);
 if(argc>1 && string(argv[1])=="--expdump"){exp_test(rng,true);return 0;}
 exp_test(rng);envelope_test();unsupported_test();
 Stats stats[3];
 int cases=argc>1?atoi(argv[1]):240;
 for(int i=0;i<cases;++i){
   int n=i%8==7?9:8;
   auto a=generate(rng,n,i%8);
   edf_test(a);dynamic_test(a);
   long double best=brute(a);
   assert(best>=0);
   for(int mode=0;mode<3;++mode){
     Stats s;
     long double got=dp(a,mode,s);
     long double tol=1e-13L*max(1.L,fabsl(best));
     if(fabsl(got-best)>tol){cerr<<"mismatch case "<<i<<" mode "<<mode<<" "<<best<<" "<<got<<"\n";return 1;}
     stats[mode].sum(s);
   }
 }
 cout<<"seed 2026122005 cases "<<cases<<" valid-window orders "<<perms_seen<<" budget-feasible "<<feasible_seen<<" EDF states "<<edf_checks<<" bill-prefix checks "<<bill_checks<<" exp intervals 4000\n";
 cout<<"dynamic checks "<<dynamic_checks<<" tighter "<<dynamic_tighter<<" extra budget rejects "<<dynamic_reject<<" undo checks "<<dynamic_undo_checks<<"\n";
 cout<<"star tighter "<<star_tighter<<" extra budget rejects "<<star_reject<<" row-column extra tighter "<<star_rc_tighter<<" additional budget rejects "<<star_rc_reject<<"\n";
 for(int i=0;i<3;++i){
   auto s=stats[i];
   cout<<"mode "<<i<<" added "<<s.added<<" expanded "<<s.expanded<<" cheap reject "<<s.cheap_reject<<" pair reject "<<s.pair_reject<<" union reject "<<s.union_reject<<" peak labels "<<s.peak_labels<<" budget reject "<<s.budget_reject<<"\n";
 }
}
