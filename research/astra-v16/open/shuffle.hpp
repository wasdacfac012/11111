#pragma once
// Input type aliases and objective come from routing, no independent I/O here.
namespace interlace16 {
using namespace routing;
using I=__int128;
using Mask=bitset<Max>;
constexpr I invalid=-(I(1)<<124);
struct Product {
    struct Edge {int parent,x;};
    struct V {
       Mask members,need;
       int length=0,lower=0,upper=n;
       long long tokens=0;
       vector<Edge> in;
    };
    struct DAG {
        Mask group;
        vector<V> v;
        vector<int> offset;
        void build(const Mask& G,const vector<Seq>& routes){
            group=G;int m=G.count();v.clear();
            vector<vector<Mask>> levels(m+1);
            for(auto&p:routes){
                Mask s;levels[0]={s};int k=0;
                for(int x:p)if(G[x]){
                    s.set(x);++k;auto& row=levels[k];
                    if(find(row.begin(),row.end(),s)==row.end())row.push_back(s);
                }
            }
            offset.resize(m+2);
            for(int k=0;k<=m;k++){
                offset[k]=v.size();
                for(auto&s:levels[k]){
                    V a;a.members=s;a.length=k;
                    for(int x=0;x<n;x++)if(G[x]){
                        if(s[x]){
                            a.tokens+=job[x].tok;
                            a.lower=max(a.lower,Lo[x]+1);a.need|=preds[x];
                        }else a.upper=min(a.upper,Hi[x]);
                    }
                    a.need&=~G;
                    if(k)for(int w=offset[k-1];w<offset[k];w++){
                       if((v[w].members&~s).any())continue;
                       Mask r=s^v[w].members;
                       int x=0;
                       while(!r[x])++x;
                       a.in.push_back({w,x});
                    }
                    v.push_back(move(a));
                }
            }
            offset[m+1]=v.size();
        }
    };
    DAG A,B;
    long long seams=0,states=0,labels=0,relaxations=0;
    bool complete=false;
    I best=invalid;
    vector<I> edgeValue;
    static inline Edge incoming(const V&l,const V&r,int slot){
        return slot<int(l.in.size())?l.in[slot]:r.in[slot-l.in.size()];
    }
    static int degree(const V&l,const V&r){return int(l.in.size()+r.in.size());}
    static bool legal(const V&l,const V&r){
        int k=l.length+r.length;
        return k>=max(l.lower,r.lower)&&k<=min(l.upper,r.upper)
            &&(l.need&~r.members).none()&&(r.need&~l.members).none();
    }
    // Equivalent to an explicitly enumerated DAG, with 128-bit integer
    // objective and one predecessor byte per terminal candidate.
    Seq solve(const vector<Seq>& pool,Mask group,long long H,double until=1.e50){
        complete=false;seams=states=labels=relaxations=0;best=invalid;
        if(pool.empty()||pool.size()>60||!group.count()||group.count()>=unsigned(n))return {};
        Mask other=~group;for(int x=n;x<Max;x++)other.reset(x);
        A.build(group,pool);B.build(other,pool);
        int h=A.v.size(),w=B.v.size();
        if(1LL*h*w>12000000||sec()>until)return {};
        vector<int> index(h*w,-1);
        for(int i=0;i<h;i++){
            if(!(i&127)&&sec()>until)return {};
            auto&l=A.v[i];
            for(int j=B.offset[min(int(B.offset.size())-1,max(0,l.lower-l.length))];j<int(B.v.size());j++){
                auto&r=B.v[j];if(l.length+r.length>l.upper)break;
                ++seams;if(!legal(l,r))continue;
                ++states;
                index[i*w+j]=labels;
                labels+=degree(l,r);if(labels>3000000)return {};
            }
        }
        if(index.back()<0)return {};
        edgeValue.resize(n*n);
        for(int x=0;x<n;x++)for(int y=0;y<n;y++)
            edgeValue[x*n+y]=I(500000LL*arc[x][y].gain-H*arc[x][y].risk)*capB;
        vector<I> dp(labels,invalid);
        vector<unsigned char> back(labels,255);
        for(int i=0;i<h;i++){
            if(!(i&31)&&sec()>until)return {};
            const auto&l=A.v[i];
            for(int j=B.offset[min(int(B.offset.size())-1,max(0,l.lower-l.length))];j<w;j++){
                const auto&r=B.v[j];int k=l.length+r.length;
                if(k>l.upper)break;
                int here=index[i*w+j];
                if(here<0||!k)continue;
                for(int a=0;a<degree(l,r);a++){
                    Edge e=incoming(l,r,a);int x=e.x;
                    if(Lo[x]>=k||Hi[x]<k-1)continue;
                    bool left=a<int(l.in.size());
                    int y=left?e.parent:i,z=left?j:e.parent;
                    int prev=index[y*w+z];if(prev<0)continue;
                    auto&l0=A.v[y];auto&r0=B.v[z];
                    I top=k==1?0:invalid;int from=255;
                    for(int b=0;b<degree(l0,r0);b++){
                        if(dp[prev+b]==invalid)continue;
                        ++relaxations;
                        int t=incoming(l0,r0,b).x;
                        I v=dp[prev+b]+edgeValue[t*n+x];
                        if(v>top){top=v;from=b;}
                    }
                    if(top!=invalid){
                       dp[here+a]=top-I(500000)*H*(l0.tokens+r0.tokens)*job[x].fee;
                       back[here+a]=from;
                    }
                }
            }
        }
        int i=h-1,j=w-1,slot=-1;
        for(int a=0;a<degree(A.v.back(),B.v.back());a++){
            I z=dp[index.back()+a];
            if(z>best){best=z;slot=a;}
        }
        complete=true;
        if(slot<0)return {};
        Seq out(n);
        for(int k=n-1;k>=0;k--){
            auto&l=A.v[i];auto&r=B.v[j];
            Edge e=incoming(l,r,slot);out[k]=e.x;
            int q=back[index[i*w+j]+slot];
            if(slot<int(l.in.size()))i=e.parent;else j=e.parent;
            slot=q;
        }
        return out;
    }
};
}
