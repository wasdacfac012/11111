#pragma once
#include "profile.hpp"
// Same all-directed-pairs relaxation as Order::compute, faster asymptotically.
// All cost-sensitive comparisons are 64-bit integer cross products.
namespace profile {
struct Cell{
    Block q;
    int size;
};
struct Piece{
    Load z;
    int count;
};
struct Array {
    vector<Cell> list;
    vector<Piece> scan;
    Block whole{};
    void build(){
        whole={};scan.clear();scan.push_back({{},0});
        for(auto x:list){
            whole=cat(whole,x.q);
            scan.push_back({whole.z,scan.back().count+x.size});
        }
    }
    Piece through(Load z)const{
        int l=0,h=list.size();
        while(l<h){
            int i=(l+h)/2;
            if(flip(list[i].q.z,z)>=0)l=i+1;else h=i;
        }
        return scan[l];
    }
    I64 cross(Load z)const{
        Load u=through(z).z;
        return u.tok*z.fee+z.tok*(whole.z.fee-u.fee);
    }
};
struct Rows{
    vector<Array> pref,suff;
    void build(const Seq& chain,vector<Load>& ratios){
        int n=chain.size();
        pref.resize(n+1);suff.resize(n+1);
        pref[0].build();suff[n].build();
        for(int i=0;i<n;i++){
            auto& a=pref[i+1];
            a.list=pref[i].list;
            Cell e{atom(chain[i]),1};
            while(!a.list.empty()&&earlier(e.q,a.list.back().q)){
                e.q=cat(a.list.back().q,e.q);e.size+=a.list.back().size;a.list.pop_back();
            }
            ratios.push_back(e.q.z);
            a.list.push_back(e);a.build();
        }
        for(int i=n-1;i>=0;--i){
            auto& a=suff[i];auto& old=suff[i+1].list;
            Cell e{atom(chain[i]),1};
            int t=0;
            while(t<int(old.size())&&earlier(old[t].q,e.q)){
                e.q=cat(e.q,old[t].q);e.size+=old[t++].size;
            }
            ratios.push_back(e.q.z);
            a.list={e};a.list.insert(a.list.end(),old.begin()+t,old.end());a.build();
        }
    }
};
struct FastOrder{
    vector<Rows> data;
    vector<Load> ratios;
    Array global;
    I64 minBill=0,cost[Max][Max];
    I64 cp[Max][Max],cs[Max][Max];
    struct Alien {I64 left[Max],right[Max];};
    void compute(const vector<Seq>& chains,bool monotone=false){
        data.clear();data.resize(chains.size());ratios.clear();global.list.clear();
        for(int i=0;i<int(chains.size());++i){
            data[i].build(chains[i],ratios);
            for(auto& x:data[i].pref.back().list)global.list.push_back(x);
        }
        sort(ratios.begin(),ratios.end(),[](Load a,Load b){return flip(a,b)>0;});
        sort(global.list.begin(),global.list.end(),[](const Cell& a,const Cell& b){return earlier(a.q,b.q);});
        global.build();minBill=fixedBill+global.whole.inside;
        for(int i=0;i<n;i++)fill_n(cost[i],n,INF);
        for(auto& q:chains)for(int i=0;i<int(q.size());i++)for(int j=i+1;j<int(q.size());j++)cost[q[i]][q[j]]=minBill;
        Seq ids(chains.size());iota(ids.begin(),ids.end(),0);
        if(monotone)stable_sort(ids.begin(),ids.end(),[&](int a,int b){return chains[a].size()<chains[b].size();});
        for(int ai=0;ai<int(ids.size());ai++)for(int bi=ai+1;bi<int(ids.size());++bi){
            int a=ids[ai],b=ids[bi];
            const auto& A=data[a];const auto& B=data[b];
            int f=chains[a].size(),g=chains[b].size();
            if(monotone){
                ratios.clear();
                auto gather=[&](const Rows& x,int len){
                    for(int j=0;j<len;j++){
                        ratios.push_back(x.pref[j+1].list.back().q.z);
                        ratios.push_back(x.suff[j].list.front().q.z);
                    }
                };
                gather(A,f);gather(B,g);
                sort(ratios.begin(),ratios.end(),[](Load p,Load q){return flip(p,q)>0;});
            }
            auto outside=[&](Load x){
                return global.cross(x)-A.pref[f].cross(x)-B.pref[g].cross(x);
            };
            auto prepare=[&](const Rows& d,Alien& e,int t){
                e.left[0]=e.right[t]=0;
                for(int i=1;i<=t;i++){
                    Cell w=d.pref[i].list.back();
                    e.left[i]=e.left[i-w.size]+outside(w.q.z);
                }
                for(int i=t-1;i>=0;--i){
                    Cell w=d.suff[i].list.front();
                    e.right[i]=e.right[i+w.size]+outside(w.q.z);
                }
            };
            Alien U,V;
            prepare(A,U,f);prepare(B,V,g);
            for(int j=0;j<=g;j++)cp[0][j]=cs[f][j]=0;
            for(int i=1;i<=f;++i){
                Cell x=A.pref[i].list.back(),y=A.suff[f-i].list.front();
                for(int j=0;j<=g;j++){
                    cp[i][j]=cp[i-x.size][j]+B.pref[j].cross(x.q.z);
                    cs[f-i][j]=cs[f-i+y.size][j]+B.suff[j].cross(y.q.z);
                }
            }
            I64 outsideBill=minBill-A.pref[f].whole.inside-B.pref[g].whole.inside-cp[f][g]-U.left[f]-V.left[g];
            for(int i=0;i<f;++i){
                const int u=chains[a][i];
                I64 fee[Max];int pivot=0;
                for(int j=0;j<=g;++j){
                    const auto &ap=A.pref[i],&bp=B.pref[j],&as=A.suff[i+1],&bs=B.suff[j];
                    Block front{ap.whole.z+bp.whole.z,ap.whole.inside+bp.whole.inside+cp[i][j]};
                    Block tail{as.whole.z+bs.whole.z,as.whole.inside+bs.whole.inside+cs[i+1][j]};
                    I64 inside=cat(cat(front,atom(u)),tail).inside;
                    Piece l1,l2,r1,r2;
                    auto center=[&](Load z){
                        l1=ap.through(z);l2=bp.through(z);
                        r1=as.through(z);r2=bs.through(z);
                        return job[u]+front.z-l1.z-l2.z+r1.z+r2.z;
                    };
                    int l=0,h=ratios.size();
                    if(monotone){
                        // At fixed ratio, the center equation is nondecreasing
                        // as the gap advances. Both breakpoints move forward.
                        while(pivot<h&&flip(ratios[pivot],center(ratios[pivot]))>=0)++pivot;
                        l=pivot;
                    }else while(l<h){
                        int m=(l+h)/2;
                        Load z=ratios[m];
                        if(flip(z,center(z))>=0)l=m+1;
                        else h=m;
                    }
                    Load z=center(l?ratios[l-1]:Load{0,1});
                    I64 mixed=U.left[l1.count]+V.left[l2.count]+U.right[i+1+r1.count]+V.right[j+r2.count]+outside(z);
                    fee[j]=outsideBill+inside+mixed;
                }
                I64 t=INF;
                for(int j=0;j<g;++j)cost[u][chains[b][j]]=t=min(t,fee[j]);
                t=INF;
                for(int j=g-1;j>=0;--j)cost[chains[b][j]][u]=t=min(t,fee[j+1]);
            }
        }
    }
};
}
