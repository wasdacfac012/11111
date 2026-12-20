#define UNIT_TEST
#define PACK
#include "anchor.cpp"
int main(){
  mt19937 rng(87542);L tested=0,rollouts=0,perms=0;
  for(int trial=0;trial<1000;trial++){
     n=2+rng()%10;Seq x(n),y(n);iota(x.begin(),x.end(),0);y=x;
     shuffle(x.begin(),x.end(),rng);shuffle(y.begin(),y.end(),rng);
     for(int i=0;i<n;i++)for(int j=0;j<n;j++)road.d[i][j]=i==j?0:int(rng()%101)-50;
     int balance[Max]{};Relink state[2];
     for(int h=0;h<n;h++){
       auto &s=state[h&1],&r=state[1-(h&1)];
       s.prep(x[h]);--balance[x[h]];
       for(int q=h;q<n;q++){
          ++balance[y[q]];
          Seq u,v;
          for(int i=0;i<n;i++){if(balance[i]>0)u.push_back(i);if(balance[i]<0)v.push_back(i);}
          L low=INF;
          do{
             L sum=0;for(int k=0;k<int(v.size());k++)sum+=road.d[u[k]][v[k]];
             low=min(low,sum);
          }while(next_permutation(v.begin(),v.end()));
          assert(s.f.total+s.quote(x[h],y[q])==low);
          r.extend(s,x[h],y[q]);assert(r.f.total==low);++tested;
          --balance[y[q]];
       }
       ++balance[y[h]];r.extend(s,x[h],y[h]);
     }
  }
  for(int trial=0;trial<750;trial++){
    n=3+rng()%6;Seq seq(n);iota(seq.begin(),seq.end(),0);
    fixedBill=100;Q=n*10000;capB=100000000;
    for(int i=0;i<n;++i){
      low[i]=Lo[i]=rng()%(i+1);
      high[i]=Hi[i]=i+rng()%(n-i);
      pred[i].reset();
      for(int j=0;j<i;j++)if(rng()%7==0){pred[i].set(j);pred[i]|=pred[j];}
      preds[i]=pred[i];loads[i]=job[i]={int(rng()%50),int(1+rng()%10)};
    }
    for(int i=0;i<=n;i++){
       road.root[i]=i?i-1:n;for(int j=0;j<=n;++j)mat[i][j]=i==j?0:int(rng()%101)-50;
    }
    fragment::setup(seq);
    L bill=eval(seq).bill;State s{};s.tail=n;
    vector<Prev> traces{{-1,n}};L delta=0;
    for(int t=0;t<n-1;t++){
      fragment::collect(s);
      for(int j=t;j<n;j++){
        if(Lo[j]>t||(preds[j]&~s.used).any())continue;
        Seq perm(seq.begin(),seq.begin()+t);perm.push_back(j);
        L donor=bill;Seq rem;
        for(int w=t;w<n;w++)if(w!=j){
           rem.push_back(w);
           if(w<j)donor+=flip(job[w],job[j]);
        }
        Move m{0,0,donor,delta+mat[s.tail][road.root[j]],0,short(j)};
        double got=fragment::solve(m,t,t,traces,false,.12,bill,true);
        double lowCost=1.e40;
        do{
          ++perms;
          bool ok=true;
          for(int k=0;k<int(rem.size());k++){
             int w=rem[k];
             if(w+1<n&&w+1!=j&&(k+1>=int(rem.size())||rem[k+1]!=w+1))ok=false;
          }
          if(!ok)continue;
          Seq p=perm;p.insert(p.end(),rem.begin(),rem.end());
          auto truth=eval(p);if(truth.bill==INF)continue;
          int h=n;double value=.12*(truth.bill-bill);
          for(int u:p)value+=mat[h][road.root[u]],h=u;
          value+=mat[h][road.root[n]];
          lowCost=min(lowCost,value);
        }while(next_permutation(rem.begin(),rem.end()));
        assert((lowCost>1.e30&&got>1.e30)||abs(got-lowCost)<1.e-6);++rollouts;
      }
      traces.push_back({t,t});delta+=mat[s.tail][road.root[t]];
      s.tail=t;s.used.set(t);
    }
  }
  cout<<"negative_cost_updates "<<tested<<" rollout_checks "<<rollouts<<" suffix_orders "<<perms<<" violations 0\n";
}
