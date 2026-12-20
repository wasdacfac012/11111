#pragma once
// Exact minimum bill for a chain cover and a forced contiguous word.
// Other precedence relations and position windows are relaxed here.
namespace profile {
using namespace routing;
struct Block {Load z; I64 inside=0;};
using Row=vector<Block>;
inline Block atom(int i){return {job[i],0};}
inline Block cat(Block x,Block y){
    return {x.z+y.z,x.inside+y.inside+x.z.tok*y.z.fee};
}
inline bool earlier(Block x,Block y){
    return x.z.tok*y.z.fee<y.z.tok*x.z.fee;
}
inline void append(Row& out,Block x){
    while(!out.empty()&&earlier(x,out.back())){
        x=cat(out.back(),x);out.pop_back();
    }
    out.push_back(x);
}
inline I64 sumMerged(const Row& a,const Row& b){
    size_t i=0,j=0;
    I64 tok=0,c=fixedBill;
    while(i<a.size()||j<b.size()){
        const Block& x=(j==b.size()||(i<a.size()&&earlier(a[i],b[j])))?a[i++]:b[j++];
        c+=x.inside+tok*x.z.fee;tok+=x.z.tok;
    }
    return c;
}
struct Engine {
    vector<Seq> chain;
    vector<Row> full;
    Row before[Max],after[Max];
    int owner[Max],rank[Max];
    I64 cost[Max][Max];
    vector<Seq> cover(){
        vector<int> prior(n,-1),next(n,-1),active(n,-1);
        auto go=[&](auto&& self,int x,int key)->bool{
            if(active[x]==key)return false;
            active[x]=key;
            for(int j=succs[x]._Find_first();j<n;j=succs[x]._Find_next(j)){
                if(prior[j]<0||self(self,prior[j],key)){
                    prior[j]=x;next[x]=j;return true;
                }
            }
            return false;
        };
        for(int i=0;i<n;++i)go(go,i,i);
        vector<Seq> ans;
        for(int i=0;i<n;i++)if(prior[i]<0){
            Seq z;for(int j=i;j>=0;j=next[j])z.push_back(j);
            ans.push_back(z);
        }
        return ans;
    }
    void init(vector<Seq> c){
        chain=move(c);full.clear();
        full.resize(chain.size());
        for(int i=0;i<int(chain.size());++i){
            const auto& a=chain[i];
            for(int t=0;t<int(a.size());++t){
                int x=a[t];owner[x]=i;rank[x]=t;
                before[x]=full[i];
                append(full[i],atom(x));
                after[x].clear();
                for(int k=t+1;k<int(a.size());++k)append(after[x],atom(a[k]));
            }
        }
    }
    I64 word(const Seq& p)const{
        if(p.empty())return INF;
        int first[Max],last[Max];
        fill_n(first,chain.size(),-1);
        Block m{};
        for(int x:p){
            int i=owner[x];
            if(first[i]<0)first[i]=x;
            else if(rank[x]!=rank[last[i]]+1)return INF;
            last[i]=x;m=cat(m,atom(x));
        }
        Row front,tail,rest;
        for(int i=0;i<int(chain.size());++i){
            if(first[i]<0)rest.insert(rest.end(),full[i].begin(),full[i].end());
            else{
                auto& left=before[first[i]];auto& right=after[last[i]];
                front.insert(front.end(),left.begin(),left.end());
                tail.insert(tail.end(),right.begin(),right.end());
            }
        }
        sort(front.begin(),front.end(),earlier);
        sort(tail.begin(),tail.end(),earlier);
        sort(rest.begin(),rest.end(),earlier);
        append(front,m);
        for(auto& x:tail)append(front,x);
        return sumMerged(front,rest);
    }
    void matrix(){
        // Filter the global sorted stream once for each pair of chains.
        vector<pair<Block,int>> global;
        for(int i=0;i<int(chain.size());++i)for(auto x:full[i])global.push_back({x,i});
        sort(global.begin(),global.end(),[](const auto& a,const auto& b){return earlier(a.first,b.first);});
        Row rest,tmp,tail;
        rest.reserve(n);tmp.reserve(n);tail.reserve(n);
        for(int i=0;i<=n;++i)fill_n(cost[i],n+1,INF);
        for(int a=0;a<int(chain.size());a++){
            for(int b=a;b<int(chain.size());b++){
                rest.clear();
                for(auto& q:global)if(q.second!=a&&q.second!=b)rest.push_back(q.first);
                if(a==b){
                    int f=chain[a].front(),l=chain[a].back();
                    cost[n][f]=sumMerged(rest,after[f])+job[f].tok*(totalFee()-job[f].fee);
                    cost[l][n]=sumMerged(rest,before[l])+(totalTok()-job[l].tok)*job[l].fee;
                }
                auto one=[&](int u,int v){
                    if(a==b&&rank[v]!=rank[u]+1)return;
                    tmp.clear();tail.clear();
                    if(a==b){tmp=before[u];tail=after[v];}
                    else{
                        merge(before[u].begin(),before[u].end(),before[v].begin(),before[v].end(),back_inserter(tmp),earlier);
                        merge(after[u].begin(),after[u].end(),after[v].begin(),after[v].end(),back_inserter(tail),earlier);
                    }
                    append(tmp,cat(atom(u),atom(v)));
                    for(auto q:tail)append(tmp,q);
                    cost[u][v]=sumMerged(rest,tmp);
                };
                for(int u:chain[a])for(int v:chain[b]){
                    one(u,v);
                    if(a!=b)one(v,u);
                }
            }
        }
    }
    I64 totalFee()const{I64 p=0;for(int i=0;i<n;i++)p+=job[i].fee;return p;}
    I64 totalTok()const{I64 p=0;for(int i=0;i<n;i++)p+=job[i].tok;return p;}
};
}
