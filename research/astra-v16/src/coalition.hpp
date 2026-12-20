// Common-order DAG of an arbitrary family of complete routes.
// Enumerate its ideals in cardinality order. A state is addressed exactly
// by the whole prefix set. The 64-bit value only locates a hash-table slot.
namespace coalition {
using namespace routing;
using U=unsigned long long;
using Set=bitset<Max>;
constexpr int HSIZE=1<<17,LIM=HSIZE/2;
struct State{
   Set used,ready;
   U hash;I64 volume;
   int head;
};
struct Rec{double merit;int id,next;};
struct Engine{
 Set pred[Max],succ[Max],raw[Max];
 U salt[Max];int tab[HSIZE],seen[HSIZE]{},tick=0;
 vector<State> a,b;
 vector<Rec> from,to;
 vector<unsigned> trace;
 int peak=0,expanded=0,steps=0,rounds=0;
 Seq champion;double best=-1e99,until;
 double value(const Seq&p){
   auto v=eval(p);if(v.bill>capB)return -1e99;
   return log(max(1,Q+v.arcs.gain))-v.bill*invB-v.arcs.risk/500000.;
 }
 bool insert(const State&s,int x,double z,int back){
   U hash=s.hash^salt[x];int h=unsigned(hash)&(HSIZE-1);
   Set u=s.used;u[x]=1;
   while(seen[h]==tick){
      State &q=b[tab[h]];
      if(hash==q.hash&&q.used==u){
         int id=trace.size();
         trace.push_back((unsigned(back)<<9)|unsigned(x));
         to.push_back({z,id,q.head});q.head=to.size()-1;
         return true;
      }
      h=(h+1)&(HSIZE-1);
   }
   if(b.size()==LIM)return false;
   seen[h]=tick;tab[h]=b.size();
   Set ready=s.ready;ready[x]=0;
   // The only jobs newly enabled by x are its cover successors.
   for(int j=succ[x]._Find_first();j<n;j=succ[x]._Find_next(j))
     if((pred[j]&~u).none())ready[j]=1;
   b.push_back({u,ready,hash,s.volume+job[x].tok,int(to.size())});
   to.push_back({z,int(trace.size()),-1});
   trace.push_back((unsigned(back)<<9)|unsigned(x));
   return true;
 }
 // Count ideals and all possible last actions via their unique maximal antichain.
 int budget;
 bool count(Set allowed,int d){
    budget-=d;if(budget<0)return false;
    while(allowed.any()){
       int j=allowed._Find_first();allowed.reset(j);
       if(!count(allowed&~raw[j],d+1))return false;
    }
    return true;
 }
 bool solve(const vector<Seq>&pool,int take,int span,int cap){
   int rank[Max];auto&ref=pool[0];Set all;
   for(int i=0;i<n;i++){all[i]=1;rank[ref[i]]=i;}
   for(int i=0;i<n;i++)raw[i]=all;
   for(int h=0;h<take;h++){
      Set done;
      for(int j:pool[h]){raw[j]&=done;done[j]=1;}
   }
   Set past;
   for(int i=0;i<n;i++){
     int x=ref[i];raw[x]|=past;
     if(i>=span)past.set(ref[i-span]);
   }
   // raw is transitive when span=n. For finite span close added order constraints.
   if(span<n)for(int x:ref)for(int j=raw[x]._Find_first();j<n;j=raw[x]._Find_next(j))raw[x]|=raw[j];
   // Antichain recursion visits tasks in reverse topological order.
   Set ren[Max];
   for(int i=0;i<n;i++){
     int x=ref[n-1-i];
     for(int j=raw[x]._Find_first();j<n;j=raw[x]._Find_next(j))ren[i].set(n-1-rank[j]);
   }
   for(int x=0;x<n;x++){pred[x]=raw[x];raw[x]=ren[x];succ[x].reset();}
   budget=cap;
   if(!count(all,0)||sec()>until)return false;
   Set start;
   for(int i=0;i<n;i++){
      int x=ref[i];if(pred[x].none())start.set(x);
      Set cover=pred[x];
      for(int j=i-1;j>=0&&cover.any();j--)if(cover[ref[j]]){
         int y=ref[j];succ[y].set(x);cover&=~pred[y];cover.reset(y);
      }
   }
   double H=max(1,Q+eval(champion).arcs.gain);
   trace.clear();trace.reserve(cap+1);trace.push_back(n);
   a.clear();a.push_back({{},start,0,0,0});
   from.clear();from.push_back({0.,0,-1});
   for(int t=0;t<n;t++){
      ++tick;to.clear();b.clear();peak=max(peak,int(a.size()));
      if(sec()>until)return false;
      for(auto &s:a){
         ++expanded;
         if((expanded&1023)==0&&sec()>until)return false;
         for(int x=s.ready._Find_first();x<n;x=s.ready._Find_next(x)){
            if(t<Lo[x]||t>Hi[x])continue;
            double best=-1e99;int back=-1;
            for(int j=s.head;j!=-1;j=from[j].next){
               auto &r=from[j];int last=trace[r.id]&511;
               auto e=arc[last][x];
               double z=r.merit+e.gain-H*e.risk/500000.;
               if(z>best){best=z;back=r.id;}
            }
            ++steps;
            if(trace.size()>size_t(cap)||!insert(s,x,best-H*invB*(s.volume*job[x].fee),back))return false;
         }
      }
      from.swap(to);a.swap(b);
   }
   if(a.size()!=1||trace.size()>size_t(cap+1))throw logic_error("ideal cap or connectivity");
   int r=max_element(from.begin(),from.end(),[](Rec x,Rec y){return x.merit<y.merit;})->id;
   Seq p(n);for(int i=n-1;i>=0;i--){p[i]=trace[r]&511;r=trace[r]>>9;}
   double z=value(p);
   if(z>best+1e-14)champion=p,best=z;
   ++rounds;
   return true;
 }
 Seq search(vector<Seq>pool,double end,int cap=900000){
   until=end;mt19937_64 gen(5183);
   for(int i=0;i<n;i++)salt[i]=gen();
   sort(pool.begin(),pool.end(),[&](auto&x,auto&y){return value(x)>value(y);});
   champion=pool[0];best=value(champion);
   for(int take=pool.size();take>1&&sec()<until;take=(take+1)/2){
      if(solve(pool,take,n,cap))break;
   }
   return champion;
 }
};
}
