#pragma once
// Free rectangular subsets of whole chains, keeping only the outside order.
namespace release16 {
using namespace routing;
using Exact=__int128;
constexpr int K=5;
template<int D>struct Box{
    int lo[D]{},hi[D]{},stride[D]{},width[D]{};
    int offset=0,volume=0;
    int build(int base){
        offset=base;volume=1;
        for(int a=D-1;a>=0;a--){
            width[a]=hi[a]-lo[a]+1;stride[a]=volume;
            if(a)volume*=width[a];
        }
        return volume;
    }
    inline int index(const int*q)const{
        int s=0;for(int a=1;a<D;a++)s+=(q[a]-lo[a])*stride[a];return s;
    }
};
template<int D>struct Subspace{
    static_assert(D<=K);
    Seq chain[D];int axis[Max],rank[Max],lead[Max],last[Max],length[D]{};
    bitset<Max> before[Max],after[Max];
    int need[Max][D]{};
    long long token[D][Max]{};
    Box<D> box[Max];long long volume=0,reachable=0,arrivals=0;
    int maxBox=0;
    bool complete=false;
    Exact optimum=0;
    void init(const vector<Seq>&c,const Seq&ref,unsigned subset){
        assert(__builtin_popcount(subset)==D-1);
        for(auto&q:chain)q.clear();
        int k=0;bitset<Max> active;
        for(int a=0;a<int(c.size());a++)if(subset>>a&1){
            chain[++k]=c[a];for(int x:c[a])active.set(x);
        }
        for(int x:ref)if(!active[x])chain[0].push_back(x);
        for(int a=0;a<D;a++){
            length[a]=chain[a].size();
            for(int j=0;j<length[a];j++){
                int x=chain[a][j];
                axis[x]=a;rank[x]=j;
                token[a][j+1]=token[a][j]+job[x].tok;
            }
        }
        // Reference is a topological order for the augmented graph.
        for(int x:ref){
           before[x].reset();lead[x]=Lo[x];
           auto add=[&](int y){before[x]|=before[y];before[x].set(y);lead[x]=max(lead[x],lead[y]+1);};
           if(rank[x])add(chain[axis[x]][rank[x]-1]);
           fill_n(need[x],D,0);
           for(int y:pre[x]){
               add(y);need[x][axis[y]]=max(need[x][axis[y]],rank[y]+1);
           }
           lead[x]=max(lead[x],int(before[x].count()));
        }
        for(int i=n-1;i>=0;i--){
           int x=ref[i];after[x].reset();last[x]=Hi[x];
           auto add=[&](int y){after[x]|=after[y];after[x].set(y);last[x]=min(last[x],last[y]-1);};
           if(rank[x]+1<length[axis[x]])add(chain[axis[x]][rank[x]+1]);
           for(int y:post[x])add(y);
           last[x]=min(last[x],n-1-int(after[x].count()));
        }
        volume=0;maxBox=0;
        for(int t=0;t<=n;t++){
            auto&b=box[t];
            for(int a=0;a<D;a++){
                int l=0,h=0;
                while(l<length[a]&&last[chain[a][l]]<t)++l;
                while(h<length[a]&&lead[chain[a][h]]<t)++h;
                b.lo[a]=l;b.hi[a]=h;
            }
            // Iterative tightening by the sum of the axis counts.
            for(int pass=0;pass<D;pass++){
               int s=0,u=0;for(int a=0;a<D;a++)s+=b.lo[a],u+=b.hi[a];
               bool moved=false;
               for(int a=0;a<D;a++){
                  int lo=max(b.lo[a],t-u+b.hi[a]);
                  int hi=min(b.hi[a],t-s+b.lo[a]);
                  assert(lo<=hi);
                  if(lo>b.lo[a]||hi<b.hi[a])moved=true;
                  b.lo[a]=lo;b.hi[a]=hi;
               }
               if(!moved)break;
            }
            b.build(min(1000000000LL,volume));
            volume+=b.volume;maxBox=max(maxBox,b.volume);
        }
    }
    template<class F>static inline void visit(const Box<D>&b,int t,F f){
        int q[D],sum=0;for(int a=1;a<D;a++)q[a]=b.lo[a],sum+=q[a];
        for(int s=0;s<b.volume;){
            q[0]=t-sum;
            if(q[0]>=b.lo[0]&&q[0]<=b.hi[0])f(q,s);
            ++s;
            for(int a=D-1;a>0;a--){
                ++q[a];++sum;
                if(q[a]<=b.hi[a])break;
                q[a]=b.lo[a];sum-=b.width[a];
            }
        }
    }
    Seq solve(long long H,double until=1.e50){
        if(maxBox>620000||volume>35000000)return {};
        struct Cell{Exact f[D];};
        vector<Cell> prior(maxBox),fresh(maxBox);
        vector<unsigned short> path(volume,65535);
        vector<Exact> edge(n*n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
           edge[i*n+j]=Exact(500000LL*arc[i][j].gain-H*arc[i][j].risk)*capB;
        }
        constexpr Exact neg=-(Exact(1)<<124);
        reachable=arrivals=0;complete=false;
        for(int t=1;t<=n;t++){
           if(sec()>until)return {};
           auto&b=box[t];auto&old=box[t-1];
           fill_n(fresh.data(),b.volume,[&](){Cell c;fill_n(c.f,D,neg);return c;}());
           visit(b,t,[&](int*q,int s){
               ++reachable;long long total=0;
               int task[D];
               for(int a=0;a<D;a++){
                  total+=token[a][q[a]];
                  task[a]=q[a]?chain[a][q[a]-1]:n;
               }
               int base=old.index(q);unsigned miss=0;
               for(int a=0;a<D;a++){if(q[a]<old.lo[a]||q[a]>old.hi[a]+1)return;if(q[a]>old.hi[a])miss|=1u<<a;}
               unsigned short back=0;
               for(int a=0;a<D;a++){
                   if(q[a]<=old.lo[a]||(miss&~(1u<<a)))continue;
                   int x=task[a];
                   if(last[x]<t-1||lead[x]>t-1)continue;
                   bool ok=true;
                   for(int h=0;h<D;h++)if(q[h]<need[x][h]+int(h==a))ok=false;
                   if(!ok)continue;
                   int prev=base-(a?old.stride[a]:0);
                   Exact best=t==1?0:neg;int from=7;
                   if(t>1)for(int h=0;h<D;h++){
                      Exact v=prior[prev].f[h];if(v==neg)continue;
                      int y=h==a?chain[a][q[a]-2]:task[h];
                      v+=edge[y*n+x];
                      if(v>best){best=v;from=h;}
                   }
                   if(best==neg)continue;
                   ++arrivals;
                   fresh[s].f[a]=best-Exact(500000)*H*(total-job[x].tok)*job[x].fee;
                   back|=from<<(3*a);
               }
               path[b.offset+s]=back;
           });
           fresh.swap(prior);
        }
        int q[D],a=-1;optimum=neg;
        for(int h=0;h<D;h++){
           q[h]=length[h];
           if(prior[0].f[h]>optimum)optimum=prior[0].f[h],a=h;
        }
        assert(a>=0);Seq out(n);
        for(int t=n;t>0;t--){
           const auto&b=box[t];
           int from=(path[b.offset+b.index(q)]>>(3*a))&7;
           out[t-1]=chain[a][--q[a]];a=from;
        }
        complete=true;return out;
    }
};
}
