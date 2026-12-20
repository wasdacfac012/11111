#pragma once
// Unordered binary partition chart on intervals of a legal route.
// The directed link, precedence, window and cross-bill changes are exact.
// Filtering by the scalar merit function is heuristic.
namespace restore {
using namespace routing;
struct Label{
    I64 bill;
    Link delta;
    int left,right;
    short first,last,lo,hi;
};
struct Proposal{
    Label x;
    double merit;
    bool operator<(const Proposal& y)const{return merit>y.merit;}
};
struct Range{int start=0,count=0;};
struct Expired{};
struct Chart{
    mt19937_64 rng;
    int loc[Max],cross[Max][Max];
    Load sums[Max];
    Range cell[Max][Max];
    Seq p,next;
    Sol current;
    double q0,wBill,wRisk,timeLimit,record,incident;
    int mode,width;
    long long expansions=0,composed=0,alternative=0,saved=0,charts=0,changes=0;
    long long maxKept=0;
    vector<Label> bank;
    vector<Proposal> offers;
    explicit Chart(uint64_t seed):rng(seed){}
    void updateParent(const Seq& base){
        p=base;next=base;
        current=eval(base);
        if(current.bill>capB)throw runtime_error("bad parent");
        q0=Q+current.arcs.gain;
        wRisk=q0/500000.;
        sums[0]={};
        for(int a=0;a<n;++a)loc[p[a]]=a,sums[a+1]=sums[a]+job[p[a]];
        // cross[k][r] = latest rank below k pointing into [k,r).
        // It suffices to account for direct edges across a contiguous cut.
        for(int k=1;k<n;k++){
            int latest=-1;
            for(int t=k;t<n;t++){
                for(int u:pre[p[t]])if(loc[u]<k)latest=max(latest,loc[u]);
                cross[k][t+1]=latest;
            }
        }
    }
    int leaf(int a,int b)const{return -1-a*Max-b;}
    void restoreOne(int id){
        if(id>=0){
            const auto& y=bank[id];
            restoreOne(y.left);restoreOne(y.right);
        }else{
            int a=(-1-id)/Max,b=(-1-id)%Max;
            next.insert(next.end(),p.begin()+a,p.begin()+b);
        }
    }
    void restoreBoth(const Label& x,int a,int b){
        next.assign(p.begin(),p.begin()+a);
        restoreOne(x.left);restoreOne(x.right);
        next.insert(next.end(),p.begin()+b,p.end());
    }
#include "packing.inc"
    void submit(const Label& x,int a,int b){
        int left=a?p[a-1]:n,right=b<n?p[b]:n;
        Link border=arc[left][x.first]+arc[x.last][right]-arc[left][p[a]]-arc[p[b-1]][right];
        double merit=x.delta.gain-wRisk*x.delta.risk-wBill*x.bill;
        // Every proposed interval is also a complete candidate when put
        // back into the parent at the same rank.
        if(collect&&x.lo<=a&&a<=x.hi)append(x,a,b,border);
        if(q0>0&&x.lo<=a&&a<=x.hi&&current.bill+x.bill<=capB){
            Link z=x.delta+border;
            double relative=z.gain/max(1.,q0),extra=z.risk/500000.+x.bill*invB;
            if(relative-extra>record){
                double gain=log1p(relative)-extra;
                if(gain>record+1e-14){
                    record=gain;
                    restoreBoth(x,a,b);
                    ++saved;
                }
            }
        }
        merit+=incident*(border.gain-wRisk*border.risk);
        offers.push_back({x,merit});
    }
    void pairLabels(Range A,Range B,int lenA,int a,int b,int k,I64 added){
        Link old=arc[p[k-1]][p[k]];
        for(int i=A.start;i<A.start+A.count;++i){
            const Label& x=bank[i];
            for(int j=B.start;j<B.start+B.count;++j){
                const Label& y=bank[j];
                ++expansions;
                int lo=max(int(x.lo),y.lo-lenA),hi=min(int(x.hi),y.hi-lenA);
                if(lo>hi)continue;
                ++composed;
                submit({x.bill+y.bill+added,x.delta+y.delta+arc[x.last][y.first]-old,
                        i,j,x.first,y.last,short(lo),short(hi)},a,b);
            }
        }
    }
    Range visit(int a,int b){
        auto& q=cell[a][b];
        if(q.count)return q;
        if((++alternative&255)==0&&sec()>timeLimit)throw Expired();
        int len=b-a,split[Max],m=0;
        auto add=[&](int k){
            if(k<=a||k>=b)return;
            for(int i=0;i<m;++i)if(k==split[i])return;
            split[m++]=k;
        };
        if(len<=5||mode==4||mode==5){
            for(int k=a+1;k<b;k++)add(k);
        }else{
            if(mode==2||mode==3)add(a+1),add(b-1);
            int pad=len/5;
            if(mode==0||mode==3){
                int pos=a+1+int(rng()%(len-1));
                add(pos);
            }else{
                for(int rep=0;rep<(mode==1?3:1);++rep)
                    add(a+pad+1+rng()%(len-2*pad-1));
            }
        }
        for(int z=0;z<m;z++)visit(a,split[z]),visit(split[z],b);
        offers.clear();
        for(int z=0;z<m;++z){
            int k=split[z];
            auto A=cell[a][k],B=cell[k][b];
            pairLabels(A,B,k-a,a,b,k,0);
            if(cross[k][b]<a){
                Load u=sums[k]-sums[a],v=sums[b]-sums[k];
                I64 diff=v.tok*u.fee-u.tok*v.fee;
                pairLabels(B,A,b-k,a,b,k,diff);
            }
        }
        // The unchanged fragment is retained even if its scalar value is poor.
        int lo=0,hi=n-len;
        for(int j=a;j<b;++j){
            lo=max(lo,Lo[p[j]]-j+a);
            hi=min(hi,Hi[p[j]]-j+a);
        }
        q=Range{int(bank.size()),1};
        bank.push_back({0,{},leaf(a,b),leaf(b,b),short(p[a]),short(p[b-1]),short(lo),short(hi)});
        for(int start=0;start<int(offers.size())&&q.count<width;){
            int end=min<int>(offers.size(),start+2*width);
            if(end<int(offers.size()))nth_element(offers.begin()+start,offers.begin()+end,offers.end());
            sort(offers.begin()+start,offers.begin()+end);
            for(int j=start;j<end&&q.count<width;++j){
                auto& x=offers[j].x;
                bool seen=false;
                for(int i=q.start;i<q.start+q.count;++i){
                    auto& y=bank[i];
                    if(x.first!=y.first||x.last!=y.last)continue;
                    if(x.bill==y.bill&&x.delta.gain==y.delta.gain&&x.delta.risk==y.delta.risk&&x.lo==y.lo&&x.hi==y.hi){seen=true;break;}
                    if(mode!=4&&x.lo>=y.lo&&x.hi<=y.hi&&x.bill>=y.bill&&x.delta.gain<=y.delta.gain&&x.delta.risk>=y.delta.risk){seen=true;break;}
                }
                if(!seen)bank.push_back(x),++q.count;
            }
            start=end;
        }
        maxKept=max(maxKept,(long long)bank.size());
        return q;
    }
    void run(const Seq& input,double until,int forced=-1){
        timeLimit=until;
        updateParent(input);
        bank.reserve(min<int>(n*(n+1)*6+2000,1800000));
        for(long long iter=0;sec()<until;iter++){
            double rate=1.;
            if(current.bill*invB>.999){
                static double x[]={6.,26.,130.,1.};
                rate=x[iter%4];
            }
            if(forced==4)rate=1;
            wBill=q0*rate*invB;
            incident=iter%3==1?.7:iter%3==2?.1:.35;
            record=0;
            mode=forced>=0?forced:int(iter%4);
            width=mode==4?100000:mode==0?12:mode==1?10:6;
            collect=mode==5; 
            if(collect){
                width=8;
                if(iter&&packingPrice>0)wBill=q0*invB+packingPrice;
            }
            moves.clear();
            for(auto& row:cell)fill_n(row,Max,Range{});
            bank.clear();++charts;
            bool timeout=false;
            try{
                if(collect){
                    int span=8+int(iter%3)*2;
                    for(int a=0;a<n;a++)visit(a,min(n,a+span));
                    pack();
                }else visit(0,n);
            }catch(Expired&){timeout=true;}
            if(record>0){
                auto v=eval(next);
                if(v.bill>capB)throw logic_error("invalid chart recovery");
                double actual=log((Q+v.arcs.gain)/max(q0,1.))-(v.arcs.risk-current.arcs.risk)/500000.-(v.bill-current.bill)*invB;
                if(abs(actual-record)>1e-9)throw logic_error("chart score mismatch");
                ++changes;Seq x=next;updateParent(x);
            }
            if(timeout||mode==4)break;
        }
    }
};
}
