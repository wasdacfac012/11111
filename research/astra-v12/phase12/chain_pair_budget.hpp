#pragma once
// Requires the user's routing declarations from old/AstraJoint.cpp.
// Exact sum-of-pair-projections budget relaxation, prefix version.
namespace chainpair {
using namespace routing;
struct Projection {
 int a,b,na,nb;
 vector<I64> d;
 I64 at(int u,int v)const{return d[u*(nb+1)+v];}
};
struct Model {
 vector<Seq> chains; int lane[Max],offset[Max];
 vector<vector<I64>> within,prices;
 vector<Projection> pairs;
 vector<vector<int>> index;
 I64 initialRemaining=0;
 bool hardBefore(int i,int j) const{return preds[j][i]||Hi[i]<=Lo[j];}
 void build(){
    int mate[Max],owner[Max];fill_n(mate,n,-1);fill_n(owner,n,-1);
    // Maximum-cardinality path cover on forced precedence graph.
    for(int root=0;root<n;root++){
        bitset<Max> seen;
        function<bool(int)> visit=[&](int i){
            for(int j=0;j<n;j++)if(i!=j&&hardBefore(i,j)&&!seen[j]){
                seen[j]=1;if(owner[j]<0||visit(owner[j])){mate[i]=j;owner[j]=i;return true;}
            }
            return false;
        };visit(root);
    }
    chains.clear();
    for(int i=0;i<n;i++)if(owner[i]<0){
        Seq s;for(int j=i;j>=0;j=mate[j]){
            lane[j]=chains.size();offset[j]=s.size();s.push_back(j);
            if(s.size()>size_t(n))throw runtime_error("cycle in chain cover");
        }
        chains.push_back(move(s));
    }
    int k=chains.size(),nn=0;for(auto&s:chains)nn+=s.size();
    if(nn!=n)throw runtime_error("invalid chain cover");
    within.resize(k);prices.resize(k);index.assign(k,vector<int>(k,-1));pairs.clear();initialRemaining=0;
    for(int a=0;a<k;a++){
        auto &s=chains[a];int z=s.size();
        within[a].assign(z+1,0);prices[a].assign(z+1,0);
        for(int u=z-1;u>=0;u--){
            within[a][u]=within[a][u+1]+job[s[u]].tok*prices[a][u+1];
            prices[a][u]=prices[a][u+1]+job[s[u]].fee;
        }
        initialRemaining+=within[a][0];
    }
    for(int a=0;a<k;a++)for(int b=a+1;b<k;b++){
        auto&A=chains[a];auto&B=chains[b];
        int na=A.size(),nb=B.size(),outside=n-na-nb;
        Projection p{a,b,na,nb,vector<I64>((na+1)*(nb+1),routing::INF)};
        auto set=[&](int u,int v,I64 z){p.d[u*(nb+1)+v]=z;};
        vector<int> needA(na),needB(nb);
        for(int u=0;u<na;u++)for(int v=0;v<nb;v++){
            if(hardBefore(B[v],A[u]))needA[u]=v+1;
            if(hardBefore(A[u],B[v]))needB[v]=u+1;
        }
        set(na,nb,0);
        for(int u=na;u>=0;u--)for(int v=nb;v>=0;v--){
            if(u==na&&v==nb)continue;
            int t=u+v;I64 best=routing::INF;
            // A projected position t lies at some actual position in [t,t+outside].
            if(u<na&&v>=needA[u]&&Lo[A[u]]<=t+outside&&Hi[A[u]]>=t&&p.at(u+1,v)<routing::INF)
                best=min(best,job[A[u]].tok*prices[b][v]+p.at(u+1,v));
            if(v<nb&&u>=needB[v]&&Lo[B[v]]<=t+outside&&Hi[B[v]]>=t&&p.at(u,v+1)<routing::INF)
                best=min(best,job[B[v]].tok*prices[a][u]+p.at(u,v+1));
            set(u,v,best);
        }
        if(p.at(0,0)>=routing::INF)throw runtime_error("pair projection infeasible");
        initialRemaining+=p.at(0,0);
        index[a][b]=index[b][a]=pairs.size();pairs.push_back(move(p));
    }
 }
 I64 cell(int a,int b,int u,int v)const {
    auto &p=pairs[index[a][b]];return a<b?p.at(u,v):p.at(v,u);
 }
};
struct Prefix {
 const Model *m;
 vector<int> progress;
 I64 committed,remaining,remainingPrice;
 explicit Prefix(const Model&model):m(&model),progress(model.chains.size(),0),committed(fixedBill),remaining(model.initialRemaining),remainingPrice(0){
     for(int i=0;i<n;i++)remainingPrice+=job[i].fee;
 }
 I64 lower()const{return committed+remaining;}
 I64 delta(int j)const{
     int a=m->lane[j],u=progress[a];if(u!=m->offset[j])return routing::INF;
     I64 change=m->within[a][u+1]-m->within[a][u];
     for(int b=0;b<(int)progress.size();b++)if(a!=b){
         I64 v=m->cell(a,b,u+1,progress[b]);if(v>=routing::INF)return routing::INF;
         I64 old=m->cell(a,b,u,progress[b]);if(old>=routing::INF)return routing::INF;
         change+=v-old;
     }
     return change;
 }
 I64 next(int j) const {
    I64 d=delta(j);if(d>=routing::INF)return routing::INF;
    return lower()+d+job[j].tok*(remainingPrice-job[j].fee);
 }
 bool take(int j){
    I64 d=delta(j);if(d>=routing::INF)return false;
    remainingPrice-=job[j].fee;committed+=job[j].tok*remainingPrice;remaining+=d;
    progress[m->lane[j]]++;return true;
 }
};
}
