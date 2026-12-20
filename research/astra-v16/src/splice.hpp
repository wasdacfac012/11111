// Movable disjoint strings, variable insertion positions, completely ordered backbone.
namespace splice16 {
using namespace routing;
constexpr int K=11,N=1<<K;
struct Block {
    int first,last,w,earliest,latest,need,base;
    Load load;
    Seq seq;
};
using LL=long long;
struct Solver {
    mt19937 rng;
    int count=0, wins=0;
    long long states=0,links=0,dead=0;
    double H,price;
    double weight[Max][Max];
    Seq p;
    double score;
    double value(const Seq &v) {
        auto z=eval(v);
        if(z.bill>capB)return -1e300;
        return log(double(Q+z.arcs.gain))-double(z.bill)/capB-z.arcs.risk/500000.;
    }
    int pick(int m){return (uint64_t(rng())*m)>>32;}
    void init(const Seq &v,unsigned seed,double mu=1) {
        p=v;rng.seed(seed);score=value(v);
        H=max(1,Q+eval(v).arcs.gain);price=H*mu/capB;
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)
            weight[i][j]=arc[i][j].gain-H*arc[i][j].risk/500000.;
    }
    struct Node {double v;short last;};
    // Rows for a fixed number of backbone vertices. Within each row, subsets increase.
    double d[N][K+1],fresh[N];
    int8_t parent[Max+1][N][K+1];
    Load loads[N];int lengths[N];
    int lefts[N],rights[N];
    Seq optimize(const vector<pair<int,int>>&segments,bool check=false){
        int k=segments.size(),end=1<<k;
        int who[Max];fill_n(who,n,-1);
        vector<Block> a(k);
        for(int i=0;i<k;++i){
            auto &b=a[i];auto [l,r]=segments[i];
            b.w=r-l;b.first=p[l];b.last=p[r-1];b.earliest=0;b.latest=n;
            for(int t=l;t<r;++t){
                int x=p[t];who[x]=i;
                b.earliest=max(b.earliest,Lo[x]-(t-l));
                b.latest=min(b.latest,Hi[x]-(t-l));
                b.load=b.load+job[x];b.seq.push_back(x);
            }
        }
        Seq back;
        int rank[Max],need[Max]{};
        for(int x:p)if(who[x]<0){rank[x]=back.size();back.push_back(x);}
        int m=back.size();
        for(int x:p)for(int y:pre[x]){
            int u=who[y],v=who[x];
            if(u==v)continue;
            if(v<0)need[rank[x]]|=1<<u;
            else if(u<0)a[v].base=max(a[v].base,rank[y]+1);
            else a[v].need|=1<<u;
        }
        for(int s=1;s<end;s++){
            int r=s&(s-1),j=__builtin_ctz(s);
            loads[s]=loads[r]+a[j].load;lengths[s]=lengths[r]+a[j].w;
        }
        constexpr double neg=-1e90;
        fill_n(fresh,end,neg);fresh[0]=0;
        Load prefix{}; double best=neg;int last=-1;
        for(int t=0;t<=m;t++){
            int u=t?back[t-1]:n,y=t<m?back[t]:n;
            for(int s=0;s<end;s++){
                d[s][k]=fresh[s];
                int jset=s;
                while(jset){
                    int j=__builtin_ctz(jset);jset&=jset-1;
                    d[s][j]=neg;
                }
            }
            for(int s=0;s<end;s++){
                int pos=t+lengths[s];
                Load cur=prefix+loads[s];
                double pass=neg;int source=-1;
                auto choose=[&](int x,int id){
                    if(d[s][id]==neg)return;
                    ++states;
                    double alt=d[s][id]+weight[x][y];
                    if(pass<alt){pass=alt;source=id;}
                    for(int r=end-1-s;r;r&=r-1){
                        int j=__builtin_ctz(r);
                        auto &b=a[j];
                        if((b.need&~s)||t<b.base||pos<b.earliest||pos>b.latest)continue;
                        int h=s|(1<<j);
                        double nv=d[s][id]+weight[x][b.first]-price*(cur.tok*b.load.fee);
                        ++links;
                        if(nv>d[h][j]){d[h][j]=nv;parent[t][h][j]=id;}
                    }
                };
                choose(u,k);for(int z=s;z;z&=z-1){int i=__builtin_ctz(z);choose(a[i].last,i);}
                if(t==m){if(s==end-1){last=source;best=pass;}continue;}
                fresh[s]=neg;
                if(source<0)continue;
                if(pos<Lo[y]||pos>Hi[y]||(need[t]&~s)){++dead;continue;}
                fresh[s]=pass-price*(cur.tok*job[y].fee);
                parent[t+1][s][k]=source;
            }
            if(t<m)prefix=prefix+job[y];
        }
        if(last<0)throw logic_error("lost valid path");
        Seq v;int t=m,s=end-1;
        while(s||t){
            int from=parent[t][s][last];
            if(last==k)v.push_back(back[--t]);
            else {auto&b=a[last];v.insert(v.end(),b.seq.rbegin(),b.seq.rend());s^=1<<last;}
            last=from;
        }
        reverse(v.begin(),v.end());
        if(check){
            if(eval(v).bill==INF)throw logic_error("invalid DP order");
            double ref=-1e100;
            auto obj=[&](const Seq&x){auto z=eval(x);if(z.bill==INF)return -1e100;return z.arcs.gain-H*z.arcs.risk/500000.-price*z.bill;};
            vector<int>ids(k+m);
            iota(ids.begin(),ids.end(),0);
            do{
                int b=0; Seq x;bool ok=true;
                for(int i:ids)if(i<k)x.insert(x.end(),a[i].seq.begin(),a[i].seq.end());
                else if(i-k!=b){ok=false;break;}else x.push_back(back[b++]);
                if(ok)ref=max(ref,obj(x));
            }while(next_permutation(ids.begin(),ids.end()));
            if(abs(ref-obj(v))>1e-5)throw logic_error("tangent mismatch");
        }
        return v;
    }
    vector<pair<int,int>> sample(int k){
        // Select strings with potentially valuable shortcuts and cross-links.
        vector<pair<int,int>> blocks;
        bool used[Max]{};
        int L=pick(n), span=min(n,max(25,n/(1+pick(6))));
        L=min(n-span,max(0,L-span/2));
        int T=n<=20?1:1+pick(13);
        auto at=[&](int i){return i<0||i>=n?n:p[i];};
        while(int(blocks.size())<k){
            int l=-1,r=-1;double bv=-1e99;
            for(int rep=0;rep<T;rep++){
                int i=L+pick(span),j=min(n,i+1+pick(1+pick(8)));
                if(used[i])continue;
                for(int h=i+1;h<j;++h)if(used[h]){j=h;break;}
                int a=at(i-1),b=at(i),c=at(j-1),d=at(j);
                double v=weight[a][d]-weight[a][b]-weight[c][d];
                for(auto [x,y]:blocks){
                    v=max(v,weight[a][at(x)]+weight[at(y-1)][d]-weight[a][b]-weight[c][d]-weight[at(x-1)][at(x)]);
                }
                if(v>bv){bv=v;l=i;r=j;}
            }
            if(l<0)break;
            blocks.push_back({l,r});for(int i=l;i<r;i++)used[i]=1;
        }
        return blocks;
    }
    Seq run(double deadline,int k,bool test=false) {
        do{
            auto blocks=sample(k);
            Seq v=optimize(blocks,test);double q=value(v);
            count++;
            if(q>score+1e-14){wins++;p=move(v);score=q;}
        }while(sec()<deadline);
        return p;
    }
};
}
