// Independent small exhaustive tests for RegretRankHull and regret rank arc.
#include "chain_rank_joint.hpp"
using namespace routing;
using chainpair::RegretRankHull;
using chainpair::RegretRankModel;
using chainpair::RegretArcModel;
using chainpair::Model;
using Tab=vector<pair<int,I64>>;
long long countDiscrete=0,countHull=0,countIntervals=0,countCursor=0;
void req(bool x,const char* msg){if(!x){cerr<<"FAIL "<<msg<<"\n";exit(2);}}
I64 exactFractionalFloor(const vector<Tab>& f,int frac,int target){
    // Independent LP extreme-point enumeration. In the product of the
    // simplexes of allowed integer points intersected with one equality,
    // at most one group mixes two points at a vertex. Enumerate all such
    // mixtures, including an unmixed point.
    I64 best=routing::INF;
    function<void(int,int,I64)> go=[&](int b,int t,I64 cost){
        if(b==int(f.size())){
            auto& a=f[frac];
            for(auto [x,u]:a){
                if(t==x)best=min(best,cost+u);
                for(auto [y,v]:a)if(x<y&&x<=t&&t<=y){
                    __int128 z=(__int128)(y-t)*u+(__int128)(t-x)*v;
                    I64 c=I64(z/(y-x)-(z%(y-x)<0));
                    best=min(best,cost+c);
                }
            }
            return;
        }
        if(b==frac){go(b+1,t,cost);return;}
        for(auto [q,v]:f[b])go(b+1,t-q,cost+v);
    };
    go(0,target,0);return best;
}
int hulls(int cases){
    mt19937_64 rng(0xc871ab429ULL);
    for(int k=0;k<cases;k++){
        int groups=1+rng()%5;
        vector<Tab> f;
        RegretRankHull hull;
        int l=0,h=0;
        for(int b=0;b<groups;b++){
            int lo=int(rng()%5)-2,hi=lo+rng()%6;
            I64 scale=k%5==0?100000000000LL:1;
            vector<I64> v(hi-lo+1,routing::INF);
            Tab points;
            for(int q=lo;q<=hi;q++)if(rng()%5!=0){
                // Absolute values nonnegative (regrets), while arbitrary
                // nonconvex shapes include negative slopes and holes.
                v[q-lo]=I64(rng()%101)*scale;
                points.push_back({q,v[q-lo]});
            }
            if(k%7==0&&b==0){points={{lo,I64(rng()%101)*scale}};hull.addFixed(points[0].first,points[0].second);hi=lo;}
            else hull.add(lo,hi,[&](int q){return v[q-lo];});
            f.push_back(points);l+=lo;h+=hi;
        }
        hull.finish();
        vector<I64> opt(h-l+1,routing::INF);
        function<void(int,int,I64)> disc=[&](int b,int t,I64 v){
            if(b==groups){opt[t-l]=min(opt[t-l],v);countDiscrete++;return;}
            for(auto [q,w]:f[b])disc(b+1,t+q,v+w);
        };
        disc(0,0,0);
        vector<I64> exact(h-l+1,routing::INF);
        for(int t=l;t<=h;t++){
            I64 z=routing::INF;
            for(int q=0;q<groups;q++)z=min(z,exactFractionalFloor(f,q,t));
            exact[t-l]=z;I64 a=hull.at(t);
            req(a==z,"convex exact fractional floor");
            req(a<=opt[t-l],"convex bound above integer optimum");
            countHull++;
        }
        // Cursor is independently checked in monotonically increasing
        // integer ranks, then in disjoint consecutive group intervals.
        using Cursor=astra_chainrank::ChainRankJointModel::Cursor;
        if(hull.possible){
            Cursor cur(hull);
            for(int t=hull.low;t<=hull.high;t++){
                req(cur.at(t)==exact[t-l],"cursor exact rank floor");countCursor++;
            }
            Cursor groups(hull);
            for(int t=hull.low;t<=hull.high;){
                int end=min(hull.high,t+int(rng()%4));
                int at=clamp(hull.bottom,t,end);
                I64 x=routing::INF;
                for(int q=t;q<=end;q++)x=min(x,exact[q-l]);
                req(groups.at(at)==x,"cursor disjoint grouped interval");countCursor++;
                t=end+1;
            }
        }
        req(hull.at(l-1)==routing::INF&&hull.at(h+1)==routing::INF,"out of range hull");
        for(int i=l-1;i<=h+1;i++)for(int j=i;j<=h+1;j++){
            I64 z=routing::INF,ip=routing::INF;
            for(int t=max(i,l);t<=min(j,h);t++){
                z=min(z,exact[t-l]);ip=min(ip,opt[t-l]);
            }
            I64 a=hull.interval(i,j);
            req(a==z&&a<=ip,"interval fractional/discrete envelope");
            countIntervals++;
        }
    }
    cout<<"PASS hull_cases="<<cases<<" discrete_combos="<<countDiscrete
        <<" exact_fractional_at="<<countHull<<" intervals="<<countIntervals<<" cursor_checks="<<countCursor<<"\n";
    return 0;
}
int instance(){
    AstraTextReader rd;req(rd.load()&&rd.finish(),"invalid instance");
    req(n<=10,"instance check limited to n<=10");
    Model m;m.build();RegretArcModel e(m);RegretRankModel rm(e);
    int K=m.chains.size();
    vector<RegretRankHull> sh(n),ah((n+1)*(n+1));
    for(int i=0;i<n;i++)sh[i]=rm.slot(i);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j)ah[i*(n+1)+j]=rm.arc(i,j);
    // Contradictory future-prefix progress is a necessary impossibility.
    for(int i=0;i<n;i++){
        vector<int> wrong(K,0);wrong[m.lane[i]]=m.offset[i]+1;
        req(!rm.slot(i,&wrong).possible,"past own lane slot");
        for(int j=0;j<=n;j++)if(i!=j&&e.cost(i,j)<routing::INF)
            req(!rm.arc(i,j,&wrong).possible,"past own lane arc");
        for(int j=0;j<n;j++)if(m.lane[i]!=m.lane[j]&&e.cost(i,j)<routing::INF){
            vector<int> w(K,0);w[m.lane[j]]=m.offset[j]+1;
            req(!rm.arc(i,j,&w).possible,"past partner lane arc");
        }
    }
    vector<int> nonempty(K,0);nonempty[0]=1;
    for(int j=0;j<n;j++)if(e.cost(n,j)<routing::INF)
        req(!rm.arc(n,j,&nonempty).possible,"dummy root with nonempty prefix");
    long long perms=0,valid=0,feasible=0,slots=0,arcs=0,slotStrict=0,arcStrict=0,exactPrefix=0,
      intermediate=0;
    long double sumE=0,sumR=0,sumRootRank=0,sumActual=0;
    Seq p(n);iota(p.begin(),p.end(),0);
    do{
        perms++;
        Sol sol=eval(p);if(sol.bill>=routing::INF)continue;
        valid++;feasible+=sol.bill<=capB;
        vector<vector<int>> q(n+1,vector<int>(K,0));
        vector<I64> task(n);
        for(int t=0;t<n;t++){
            int i=p[t];
            q[t+1]=q[t];q[t+1][m.lane[i]]++;
            I64 z=e.actualTask(i,q[t]);req(z<routing::INF,"finite true task regret");
            task[t]=z;
            auto& h=sh[i];
            I64 base=h.interval(h.low,h.high),rank=h.at(t),within=h.interval(Lo[i],Hi[i]);
            auto cond=rm.slot(i,&q[t]);
            req(base<=within&&within<=rank&&rank<=z,"slot rank bound chain");
            req(cond.at(t)==z,"exact slot prefix rank");
            if(t>0){
                auto earlier=rm.slot(i,&q[t/2]);
                req(rank<=earlier.at(t)&&earlier.at(t)<=z,"earlier slot prefix safe");
                intermediate++;
            }
            slots++;slotStrict+=rank>base;exactPrefix++;
        }
        for(int t=-1;t<n;t++){
            int i=t<0?n:p[t],j=t+1==n?n:p[t+1];
            I64 actual=(t<0?0:task[t])+(t+1==n?0:task[t+1]);
            I64 base=e.cost(i,j);
            auto& h=ah[i*(n+1)+j];
            I64 rank=h.at(t),range=t<0||t==n-1?rank:
                h.interval(max(Lo[i],Lo[j]-1),min(Hi[i],Hi[j]-1));
            req(base<=range&&range<=rank&&rank<=actual,"arc rank bound chain");
            auto cond=rm.arc(i,j,&q[max(t,0)]);
            req(cond.at(t)==actual,"exact arc prefix rank");
            if(t>0){
                auto earlier=rm.arc(i,j,&q[t/2]);
                req(rank<=earlier.at(t)&&earlier.at(t)<=actual,"earlier arc prefix safe");
                intermediate++;
            }
            arcs++;arcStrict+=rank>base;exactPrefix++;
            sumE+=base;sumRootRank+=range;sumR+=rank;sumActual+=actual;
        }
    }while(next_permutation(p.begin(),p.end()));
    cout<<perms<<","<<valid<<","<<feasible<<","<<slots<<","<<arcs<<","<<slotStrict<<","<<arcStrict<<","<<exactPrefix<<","<<intermediate<<","
       <<setprecision(19)<<sumE<<","<<sumRootRank<<","<<sumR<<","<<sumActual<<"\n";
    return 0;
}
int main(int argc,char**argv){
    if(argc>1&&string(argv[1])=="instance")return instance();
    return hulls(argc>1?atoi(argv[1]):3000);
}
