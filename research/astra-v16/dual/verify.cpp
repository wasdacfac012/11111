#define SKEL_LIB
#include "skeleton.cpp"
using namespace skeleton;
int main(int argc,char**argv){
 auto w=make_unique<D>();D&d=*w;
 mt19937 gen(62745);
 long long perm=0,feas=0,domains=0,pairs=0,children=0,cuts=0,cert=0,duals=0;
 for(int it=0;it<(argc>1?atoi(argv[1]):800);++it){
    n=2+(it%8); Q=1+(gen()%100000)*n;fixedBill=gen()%200000;
    Seq p(n);iota(p.begin(),p.end(),0); shuffle(p.begin(),p.end(),gen);
    for(int i=0;i<=n;++i){
       preds[i].reset();pre[i].clear();post[i].clear();job[i]={};
       for(int j=0;j<=n;++j)arc[i][j]={};
    }
    for(int i=0;i<n;++i){
       int u=p[i];
       Lo[u]=it%3?gen()%(i+1):0;Hi[u]=it%3?i+gen()%(n-i):n-1;
       job[u].fee=1+gen()%10000;job[u].tok=(it%4)?gen()%50001:4*job[u].fee;
       for(int j=0;j<n;++j){
          arc[u][j]={int(gen()%100001),int(gen()%1001)};
          if(j<i&&it%5&&gen()%7==0){preds[u].set(p[j]);pre[u].push_back(p[j]);post[p[j]].push_back(u);}
       }
    }
    Sol v=eval(p);capB=v.bill+gen()%100000000+1;
    Seq z(n);iota(z.begin(),z.end(),0);
    do{
       ++perm;
       Sol u=eval(z);if(u.bill>capB)continue;
       ++feas;
       LL b=fixedBill;Link g{};
       for(int i=0;i<n;++i){
          if(i)g=g+arc[z[i-1]][z[i]];
          for(int j=0;j<i;++j)b+=job[z[i]].fee*job[z[j]].tok;
       }
       assert(b==u.bill&&g.gain==u.arcs.gain&&g.risk==u.arcs.risk);
    }while(next_permutation(z.begin(),z.end()));
    for(int tt=0;tt<12;++tt){
      vector<pair<int,int>> seg;
      for(int t=tt%2;t<n;){
         int j=tt%3?min(n,t+1+int(gen()%3)):t+1;
         seg.push_back({t,j});t=j+1;
      }
      ++domains;
      d.cut(p,seg);auto root=d.root(p,v);
      vector<vector<int>> mp,valid;
      vector<int> col;int k=d.k,m=d.m;
      function<void()> visit=[&](){
         if((int)col.size()!=k){
            for(int t=0;t<=m;++t)if(find(col.begin(),col.end(),t)==col.end()){
               col.push_back(t);visit();col.pop_back();
            }
            return;
         }
         ++pairs;
         Seq q=d.restore(p,col.data());auto x=eval(q);
         II bill=d.base;Link g=d.edgeSum;
         bool ok=true;II c=d.off;
         for(int i=0;i<k;++i){
            int s=col[i];
            g=g+d.touch(p,i,s);bill+=d.fixed(i,s);
            for(int j=0;j<k;++j)if(col[j]<s)bill+=d.cross(j,i);
            if(s<root.l[i]||s>root.r[i]||d.cost[i][s]==D::big)ok=false;
            else c+=d.cost[i][s];
         }
         if(ok)mp.push_back(col);
         if(x.bill>capB)return;
         assert(ok&&bill==x.bill&&g.gain==x.arcs.gain&&g.risk==x.arcs.risk);
         assert(c<=d.linear(x.arcs-v.arcs,2*(x.bill-v.bill)));
         valid.push_back(col);
      };
      visit();assert(!valid.empty());
      auto inside=[&](const D::Mat&a,const vector<int>&x){
         for(int i=0;i<k;++i)if(x[i]<a.l[i]||x[i]>a.r[i])return false;
         return true;
      };
      auto check=[&](const D::Mat&a,bool ok){
         II top=D::big;
         for(auto&x:mp)if(inside(a,x)){
            II c=d.off;for(int i=0;i<k;++i)c+=d.cost[i][x[i]];top=min(top,c);
         }
         assert(ok==(top!=D::big));
         if(!ok)return;
         ++duals;
         assert(top==a.val);II v=d.off;
         for(int s=0;s<=m;++s){assert(a.v[s]<=0);v+=a.v[s];}
         for(int i=0;i<k;++i){
            v+=a.u[i];
            assert(a.l[i]<=a.to[i]&&a.to[i]<=a.r[i]);
            for(int j=0;j<i;++j)assert(a.to[i]!=a.to[j]);
            for(int t=a.l[i];t<=a.r[i];++t){
               II c=d.cost[i][t]-a.u[i]-a.v[t];assert(c>=0);
               if(t==a.to[i])assert(c==0);
            }
         }
         assert(v==top);
      };
      check(root,true);
      auto conflict=[&](const D::Mat&a){
         auto q=d.restore(p,a.to);auto rules=d.conflict(p,a,q);++cuts;
         for(auto&x:valid)if(inside(a,x)){
            if(equal(x.begin(),x.end(),a.to))continue;
            bool covered=false;
            for(auto c:rules)if(x[c.i]>=c.l&&x[c.i]<=c.r)covered=true;
            assert(covered);
         }
      };
      conflict(root);
      for(int i=0;i<k;++i)for(int t=root.l[i];t<=root.r[i];++t){
         auto a=root;bool ok=d.restrict_row(a,i,t,t);++children;
         check(a,ok);if(ok)conflict(a);
      }
      auto b=root;
      for(int s=0;s<4;++s){
         int r=gen()%k,lo=gen()%(m+1),hi=lo+gen()%(m+1-lo);
         if(lo>b.r[r]||hi<b.l[r])continue;
         bool ok=d.restrict_row(b,r,lo,hi);++children;check(b,ok);
         if(!ok)break;conflict(b);
      }
      Seq best;Sol bv=v;int left=12;
      if(d.explore(p,root,best,bv,left)){
         ++cert;
         for(auto&x:valid)assert(d.score(eval(d.restore(p,x.data())))<=d.score(v)+1e-12L);
      }
    }
 }
 cout<<"PASS instances "<<(argc>1?atoi(argv[1]):800)<<" permutations "<<perm<<" feasible "<<feas<<" domains "<<domains<<" injections "<<pairs<<" row_restrictions "<<children<<" dual_checks "<<duals<<" conflict_checks "<<cuts<<" closed_domains "<<cert<<'\n';
}
