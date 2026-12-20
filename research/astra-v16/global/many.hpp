#pragma once
namespace many {
using namespace routing;
constexpr int K=16, N=Max+1, S=1<<20;
using Mask=bitset<Max>;
using Byte=unsigned char;
using Vec=Byte __attribute__((vector_size(16)));
struct Key{
  Vec x{};
  unsigned hash()const{
    uint64_t a,b;memcpy(&a,&x,8);memcpy(&b,(const char*)&x+8,8);
    uint64_t z=a*0xd6e8feb86659fd93ULL+b*0x9e3779b97f4a7c15ULL;
    return unsigned((z^(z>>29))*0x94d049bb133111ebULL>>44);
  }
  bool operator==(const Key&v)const{return !memcmp(&x,&v.x,16);}
};
struct Entry{Key key;int first,stop;};
struct Multi{
  int k=0,axis[N],rank[N],capacity,turn=0,head[S],when[S]{};
  int order[N],anti[K+1],volume=0,count=0,cap=0;
  I64 pref[K][256]{};
  Mask pred[N],allowed[N];Key principal[N];
  vector<Entry> states;
  vector<unsigned> back;
  vector<double> cost;
  double deadline,H;
  // The true precedence cover is sufficient. Synthetic common-order arcs
  // are optional and are handled only by the antichain enumerator.
  bool cover(){
    int left[N],right[N],seen[N]{};
    fill(left,left+n,-1);fill(right,right+n,-1);
    auto add=[&](auto&&self,int x,int t)->bool{
       if(seen[x]==t)return false;seen[x]=t;
       for(int y:post[x])if(left[y]<0){left[y]=x;return true;}
       for(int y:post[x])if(self(self,left[y],t)){left[y]=x;return true;}
       return false;
    };
    for(int i=0;i<n;i++)add(add,topo[i],i+1);
    for(int i=0;i<n;i++)if(left[i]>=0)right[left[i]]=i;
    k=0;
    for(int i:topo)if(left[i]<0){
       if(k>=K)return false;
       int l=0;
       for(int j=i;j>=0;j=right[j]){
          if(l==255)return false;
          axis[j]=k;rank[j]=++l;
          pref[k][l]=pref[k][l-1]+job[j].tok;
       }
       k++;
    }
    return true;
  }
  bool enumerate(Mask m,int d){
    volume+=d;count++;
    if(volume>cap||count>S*.7||((count&4095)==0&&sec()>=deadline))return false;
    for(int i=m._Find_first();i<n;i=m._Find_next(i)){
      if(!enumerate(m&allowed[i],d+1))return false;
    }
    return true;
  }
  bool build(const vector<Seq>&pool,int take,int span,int lim,bool synthetic=false){
    Mask all;
    for(int i=0;i<n;i++){all[i]=1;order[i]=pool[0][i];}
    for(int i=0;i<n;i++)pred[i]=all;
    for(int j=0;j<take;j++){
       Mask m;for(int x:pool[j]){pred[x]&=m;m.set(x);}
    }
    if(synthetic){
       // Use the consensus order itself when the original width is too large.
       int last[K]{},length[K]{};k=0;
       for(int i=0;i<n;i++){
         int x=order[i],j=-1;
         for(int a=0;a<k;a++)if(length[a]<255&&pred[x][order[last[a]]]&&(j<0||last[j]<last[a]))j=a;
         if(j<0){if(k>=K)return false;j=k++;}
         axis[x]=j;rank[x]=++length[j];last[j]=i;
         pref[j][rank[x]]=pref[j][rank[x]-1]+job[x].tok;
       }
    }
    Mask old;
    for(int i=0;i<n;i++){
       int x=order[i];
       if(i>span)old.set(order[i-1-span]);
       pred[x]|=old;
       Key z{};z.x[axis[x]]=rank[x];
       for(int a=pred[x]._Find_first();a<n;a=pred[x]._Find_next(a)){
         if(span<n)pred[x]|=pred[a];
         auto u=principal[a].x;z.x=z.x>u?z.x:u;
       }
       principal[x]=z;
       allowed[i].reset();
       for(int j=0;j<i;j++)if(!pred[x][order[j]])allowed[i][j]=1;
    }
    volume=count=0;cap=lim;
    return enumerate(all,0);
  }
  int slot(const Key&x)const{
    int j=x.hash();while(when[j]==turn&&!(states[head[j]].key==x))j=(j+1)&(S-1);
    return j;
  }
  bool visit(const Mask&m,int d,Key q){
    int first=back.size();
    if((states.size()&1023)==0&&sec()>=deadline)return false;
    if(d==0){cost.push_back(0);back.push_back(n);}
    else{
       int t=0;I64 sum=0;
       for(int a=0;a<k;a++){t+=q.x[a];sum+=pref[a][q.x[a]];}
       for(int j=0;j<d;j++){
         int x=anti[j],from=0;double best=-1e99;
         if(Lo[x]<=t-1&&Hi[x]>=t-1){
            Key v=q;v.x[axis[x]]--;
            int pos=slot(v);
            assert(when[pos]==turn);
            auto &parent=states[head[pos]];
            for(int a=parent.first;a<parent.stop;a++){
               auto e=arc[back[a]&511][x];
               double z=cost[a]+e.gain-H*e.risk/500000.;
               if(z>best)best=z,from=a;
            }
         }
         cost.push_back(best-H*invB*((sum-job[x].tok)*job[x].fee));
         back.push_back((unsigned(from)<<9)|x);
       }
    }
    int h=slot(q);assert(when[h]!=turn);when[h]=turn;head[h]=states.size();
    states.push_back({q,first,(int)back.size()});
    for(int a=m._Find_first();a<n;a=m._Find_next(a)){
       anti[d]=order[a];auto p=principal[order[a]].x;
       Key r{q.x>p?q.x:p};
       if(!visit(m&allowed[a],d+1,r))return false;
    }
    return true;
  }
  Seq solve(double h){
    H=h;turn++;cost.clear();back.clear();states.clear();
    cost.reserve(volume+1);back.reserve(volume+1);states.reserve(count);
    Mask m;for(int i=0;i<n;i++)m[i]=true;
    if(!visit(m,0,{}))return {};
    assert((int)states.size()==count&&(int)cost.size()==volume+1);
    int p=max_element(cost.begin()+states.back().first,cost.end())-cost.begin();
    if(cost[p]<-1e90)return {};
    Seq q(n);for(int i=n-1;i>=0;i--)q[i]=back[p]&511,p=back[p]>>9;
    return q;
  }
};
}
