// Exact branch-and-bound experiment: globally fix/exclude arbitrary arcs;
// include contracts ordered blocks, rather than growing a prefix.
// Compile: g++ -O3 -std=c++17 AstraArcBB.cpp -o arcbb
// Uses the original Joint root integer weight builder, not its main or solver.
#define main astra_joint_unused_main
#include "../old/AstraJoint.cpp"
#undef main
#include "incremental_assignment.hpp"
namespace arbitrary {
using namespace routing;
using AI=astra_inc::Assignment;
using Mat=astra_inc::Matrix;
constexpr L Bad=astra_inc::FORBIDDEN;
constexpr L Infty=astra_inc::INF;
const Check* root=nullptr;
int H;L constant;
struct Node {
    vector<Seq> block;
    vector<bitset<Max>> ban;
    L fixedArc=0,fixedGainRisk=0;
};
struct Stats{
    long long nodes=0, noMatch=0, structural=0,budget=0,pruned=0,leaves=0,
      candidates=0,incUpdates=0,slotTightened=0,exactGroupTests=0,conditionalPruned=0;
    L rootUB=-1,rootSlotPenalty=0,largestLeafUpper=0;
} stats;
long long nodeLimit;
double timeLimit;
bool stopped=false,useBlockDP=true,prefixOnly=false,extraBudgetBound=true,exactGroupBranch=false,conditionalOrder=false;
int strongCount=0;
double searchStart;
Seq bestPath;
L incumbentLo=-1, bestOtherLeafUpper=-1;
long double bestScore=-1;
Sol bestSol;

bool obeysNode(const Node& x,const Seq& path) {
    if(int(path.size())!=n)return false;
    vector<int> next(n+1,-1),rank(n+1,-1);
    int i=n;
    for(int t=0;t<n;t++){
        int j=path[t];if(j<0||j>=n||rank[j]>=0||x.ban[i][j])return false;
        rank[j]=t;next[i]=j;i=j;
    }
    if(x.ban[i][n])return false;
    next[i]=n;
    for(auto& b:x.block)for(int k=0;k+1<int(b.size());k++)
        if(next[b[k]]!=b[k+1])return false;
    return true;
}
void consider(const Node& x,const Seq& path,bool leaf=false) {
    if(!obeysNode(x,path))return;
    Sol a=eval(path);
    if(a.bill>capB)return;
    stats.candidates++;
    I64 X=Q+a.arcs.gain;
    exact::Interval enclosure{0,0};
    if(X>0)enclosure=exact::exponential(X,Q+100000LL*(n-1),
             -Z(a.bill)*500000-Z(capB)*a.arcs.risk,Z(capB)*500000);
    long double val=100.L*X/(Q+100000.L*(n-1))*
      expl(-(long double)a.bill/capB-(long double)a.arcs.risk/500000);
    incumbentLo=max(incumbentLo,enclosure.lo);
    if(leaf)stats.largestLeafUpper=max(stats.largestLeafUpper,enclosure.hi);
    if(val>bestScore){
        bestScore=val;bestPath=path;bestSol=a;stats.incUpdates++;
    }
}
struct Domains {
    int m,anchor,p=0,s=0;
    Seq prefix,suffix;
    vector<int> bid,off,rank,lo,hi,len,top;
    vector<bitset<Max>> pred,succ,allowed;
    vector<L> tok,fee;
    L bill=0;
    bool build(const Node& x) {
        m=x.block.size();anchor=-1;
        bid.assign(n+1,-1);off.assign(n+1,-1);rank.assign(n+1,-1);
        lo.resize(m);hi.resize(m);len.resize(m);tok.assign(m,0);fee.assign(m,0);
        pred.resize(m);succ.resize(m);allowed.resize(m);
        for(int k=0;k<m;k++){
            len[k]=x.block[k].size();
            for(int z=0;z<len[k];z++){
                int i=x.block[k][z];bid[i]=k;off[i]=z;
                if(i==n){anchor=k;continue;}
                tok[k]+=job[i].tok;fee[k]+=job[i].fee;
            }
        }
        if(anchor<0)return false;
        auto& a=x.block[anchor];int mid=off[n];
        suffix.assign(a.begin(),a.begin()+mid);prefix.assign(a.begin()+mid+1,a.end());
        p=prefix.size();s=suffix.size();
        for(int i=0;i<p;i++)rank[prefix[i]]=i;
        for(int i=0;i<s;i++)rank[suffix[i]]=n-s+i;
        for(int i=0;i<n;i++)if(bid[i]==anchor &&
            (!(Lo[i]<=rank[i]&&rank[i]<=Hi[i]) || root->slot.w[i][rank[i]]==-inf))return false;
        for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(graph.prec[j][i]){
            int a=bid[i],b=bid[j];
            if(a==anchor&&b==anchor){if(rank[i]>=rank[j])return false;}
            else if(a==anchor){if(rank[i]>=p)return false;} // suffix cannot precede remaining
            else if(b==anchor){if(rank[j]<p)return false;} // remaining cannot precede prefix
            else if(a==b){if(off[i]>=off[j])return false;}
            else pred[b].set(a);
        }
        for(int k=0;k<m;k++)if(k!=anchor){
            lo[k]=p;hi[k]=n-s-len[k];
            for(int z=0;z<len[k];z++){
                int i=x.block[k][z];
                lo[k]=max(lo[k],Lo[i]-z);hi[k]=min(hi[k],Hi[i]-z);
            }
            if(lo[k]>hi[k])return false;
        }
        // Two blocks cannot overlap. If even their outer start intervals
        // prohibit one relative order, add the opposite order to the DAG.
        for(int a=0;a<m;a++)if(a!=anchor)
          for(int b=0;b<m;b++)if(a!=b&&b!=anchor)
              if(lo[b]+len[b]>hi[a])pred[b].set(a);
        for(int k=0;k<m;k++)for(int j=0;j<m;j++)if(pred[j][k])pred[j]|=pred[k];
        for(int i=0;i<m;i++)if(pred[i][i])return false;
        for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(pred[j][i])succ[i].set(j);
        for(int i=0;i<m;i++)if(i!=anchor){
            int l=p,h=n-s-len[i];
            for(int j=0;j<m;j++)if(pred[i][j])l+=len[j];
            for(int j=0;j<m;j++)if(succ[i][j])h-=len[j];
            lo[i]=max(lo[i],l);hi[i]=min(hi[i],h);
            top.push_back(i);
        }
        sort(top.begin(),top.end(),[&](int a,int b){return pred[a].count()<pred[b].count();});
        for(int i:top)for(int j:top)if(pred[i][j])lo[i]=max(lo[i],lo[j]+len[j]);
        for(auto it=top.rbegin();it!=top.rend();++it)
          for(int j:top)if(succ[*it][j])hi[*it]=min(hi[*it],hi[j]-len[*it]);
        for(int b:top){
            if(lo[b]>hi[b])return false;
            int low=n,high=-1;
            for(int t=lo[b];t<=hi[b];t++){
                bool ok=true;
                for(int z=0;z<len[b];z++)if(root->slot.w[x.block[b][z]][t+z]==-inf){ok=false;break;}
                if(ok){allowed[b].set(t);low=min(low,t);high=max(high,t);}
            }
            if(high<0)return false;
            lo[b]=low;hi[b]=high;
        }
        // Exact fixed task costs and pair-min aggregate-block budget relaxation.
        auto internal=[](const Seq& a){
            L k=0,oo=0,pp=0;
            for(int i:a){k+=oo*job[i].fee;oo+=job[i].tok;pp+=job[i].fee;}
            return array<L,3>{k,oo,pp};
        };
        auto a0=internal(prefix),aN=internal(suffix);
        bill=fixedBill+a0[0]+aN[0]+a0[1]*aN[2];
        for(int b:top){
            auto a=internal(x.block[b]);
            bill+=a[0]+a0[1]*a[2]+a[1]*aN[2];
        }
        for(int a:top)for(int b:top)if(a<b){
            L ab=tok[a]*fee[b],ba=tok[b]*fee[a];
            if(pred[b][a])bill+=ab;
            else if(pred[a][b])bill+=ba;
            else bill+=min(ab,ba);
        }
        return true;
    }
    bool adjacent(int a,int b) const {
        if(a==b)return m==1;
        if(a==anchor)return allowed[b][p];
        if(b==anchor)return allowed[a][n-s-len[a]];
        if(pred[a][b]||(succ[a]&pred[b]).any())return false;
        for(int t=lo[a];t<=hi[a];t++)
            if(allowed[a][t]&&t+len[a]<n&&allowed[b][t+len[a]])return true;
        return false;
    }
    bool rankMatchAdjacent(const AI& slots,const Node& x,int a,int b)const{
        if(a==anchor)return slots.mate[x.block[b].front()]==p;
        if(b==anchor)return slots.mate[x.block[a].back()]==n-s-1;
        return slots.mate[x.block[a].back()]+1==slots.mate[x.block[b].front()];
    }
};
struct Relaxation {
    Domains d;
    AI arcs,slots;
    vector<vector<L>> res;
    L U=0,slotCorr=0;
    enum Error{NONE,STRUCTURAL,BUDGET,MATCH};
    Error build(const Node& x){
        if(!d.build(x))return STRUCTURAL;
        if(d.bill>capB)return BUDGET;
        int m=d.m;
        auto a=make_shared<Mat>(m),g=make_shared<Mat>(m);
        for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(d.adjacent(i,j)){
            int u=x.block[i].back(),v=x.block[j].front();
            if(!x.ban[u][v]&&root->arcs.w[u][v]!=-inf){
                (*a)(i,j)=root->arcs.w[u][v];
                (*g)(i,j)=c.arcBenefit(u,v);
            }
        }
        if(!arcs.solve(a))return MATCH;
        auto w=make_shared<Mat>(n);
        for(int i=0;i<n;i++){
            int b=d.bid[i];
            if(b==d.anchor)(*w)(i,d.rank[i])=root->slot.w[i][d.rank[i]];
            else for(int t=d.lo[b];t<=d.hi[b];t++)if(d.allowed[b][t])
                (*w)(i,t+d.off[i])=root->slot.w[i][t+d.off[i]];
        }
        if(!slots.solve(w))return MATCH;
        // Every true block has one contiguous placement. A path of intervals
        // covers each remaining rank once; repeating or omitting a block is a
        // relaxation. Slot dual prices correct missing/repeated identities.
        res.assign(m,vector<L>(n,Bad));
        for(int b:d.top)for(int t=d.lo[b];t<=d.hi[b];t++)if(d.allowed[b][t]){
            L r=0;
            for(int z=0;z<d.len[b];z++){
                int i=x.block[b][z],k=t+z;
                r+=root->slot.w[i][k]-slots.u[i]-slots.v[k];
            }
            res[b][t]=r;
        }
        if(useBlockDP){
            vector<L> dp(n+1,Bad);dp[d.p]=0;
            for(int t=d.p;t<n-d.s;t++)if(dp[t]!=Bad)for(int b:d.top)
                if(res[b][t]!=Bad)dp[t+d.len[b]]=max(dp[t+d.len[b]],dp[t]+res[b][t]);
            if(dp[n-d.s]==Bad)return MATCH;
            slotCorr=dp[n-d.s];
            if(slotCorr<0)stats.slotTightened++;
        }
        U=exact::ub(H,constant+x.fixedArc+arcs.score+slots.score+slotCorr);
        if(extraBudgetBound){
            AI ga;if(!ga.solve(g))throw logic_error("equivalent gain match failed");
            L score=x.fixedGainRisk+ga.score-downward(Z(T)*d.bill,capB);
            U=min(U,exact::ub(H,score));
        }
        return NONE;
    }
    // Reduced-cost lower bound on the slot loss imposed by adjacency of
    // two current blocks. All their task/position cells must be selected.
    L includeLoss(const Node& x,int a,int b)const{
        (void)x;
        if(a==d.anchor)return -res[b][d.p]; // anchor task duals individually tight
        if(b==d.anchor)return -res[a][n-d.s-d.len[a]];
        L best=Bad;
        for(int t=d.lo[a];t<=d.hi[a];t++)
            if(res[a][t]!=Bad&&t+d.len[a]<n&&res[b][t+d.len[a]]!=Bad)
                best=max(best,res[a][t]+res[b][t+d.len[a]]);
        return best==Bad?Infty:-best;
    }
    // Exact position-assignment opportunity loss of the whole merged block.
    // Enumerate its legal common starts, force all its cells using inherited
    // matching/dual, and take the minimum conditional loss. Not needed for
    // proof of the cheap mode; intended only for small strong-branch tests.
    L exactMergedLoss(const Node& x,int a,int b)const{
        Seq jobs;
        if(a==d.anchor)jobs=x.block[b];
        else if(b==d.anchor)jobs=x.block[a];
        else{
            jobs=x.block[a];jobs.insert(jobs.end(),x.block[b].begin(),x.block[b].end());
        }
        if(jobs.empty())return 0;
        vector<int> starts;
        if(a==d.anchor)starts.push_back(d.p);
        else if(b==d.anchor)starts.push_back(n-d.s-d.len[a]);
        else for(int t=d.lo[a];t<=d.hi[a];t++)
            if(res[a][t]!=Bad&&t+d.len[a]<n&&res[b][t+d.len[a]]!=Bad)starts.push_back(t);
        auto first=slots.reverse(jobs.front());
        L best=Infty;
        for(int t:starts){
            stats.exactGroupTests++;
            AI z=slots;
            L fixed=0;bool ok=true;
            for(int k=0;k<int(jobs.size());k++){
                int i=jobs[k],j=t+k;
                auto tr=k?z.reverse(i):first;
                if(z.penalty(i,j,tr)>=Infty){ok=false;break;}
                fixed+=z.weight(i,j);
                if(!z.force(i,j,tr))throw logic_error("forced position infeasible");
            }
            if(ok)best=min(best,slots.score-z.score-fixed);
            if(best==0)break;
        }
        return best;
    }
    Seq path(const Node& x)const{
        Seq ans=d.prefix;
        int at=arcs.mate[d.anchor],k=1;
        while(at!=d.anchor&&k<d.m){
            ans.insert(ans.end(),x.block[at].begin(),x.block[at].end());
            at=arcs.mate[at];k++;
        }
        if(at!=d.anchor||k!=d.m)return {};
        ans.insert(ans.end(),d.suffix.begin(),d.suffix.end());return ans;
    }
    Seq slotPath()const{
        Seq ans(n,-1);for(int i=0;i<n;i++)ans[slots.mate[i]]=i;return ans;
    }
};
Node include(const Node& x,int a,int b){
    Node y=x;
    int i=x.block[a].back(),j=x.block[b].front();
    y.fixedArc+=root->arcs.w[i][j];y.fixedGainRisk+=c.arcBenefit(i,j);
    y.block[a].insert(y.block[a].end(),y.block[b].begin(),y.block[b].end());
    y.block.erase(y.block.begin()+b);return y;
}
struct Branch {int a=-1,b=-1;L incl=0,excl=0;};
Branch choose(const Node& x,const Relaxation& z){
    using Key=tuple<int,L,L,int>;
    vector<pair<Key,Branch>> candidates;
    auto key=[&](const Branch& b){
        int disagree=!z.d.rankMatchAdjacent(z.slots,x,b.a,b.b);
        return make_tuple(int(b.excl==Infty||b.incl==Infty),min(b.excl,b.incl),
                          max(b.excl,b.incl),disagree);
    };
    for(int a:z.arcs.rows){
        if(prefixOnly&&a!=z.d.anchor)continue;
        int b=z.arcs.mate[a];
        auto tr=z.arcs.reverse(a);
        L excl=Infty;
        for(int j:z.arcs.cols)if(j!=b)excl=min(excl,z.arcs.penalty(a,j,tr));
        L incl=z.includeLoss(x,a,b);
        Branch br{a,b,incl,excl};
        candidates.push_back({key(br),br});
    }
    // Stable tie order reproduces the cheap heuristic. Exact strong
    // branching may be restricted to the top K cheap choices.
    if(!exactGroupBranch){
        return max_element(candidates.begin(),candidates.end(),
          [](const auto& a,const auto& b){return a.first<b.first;})->second;
    }
    if(strongCount>0){
        stable_sort(candidates.begin(),candidates.end(),
          [](const auto& a,const auto& b){return a.first>b.first;});
        if(int(candidates.size())>strongCount)candidates.resize(strongCount);
    }
    for(auto& p:candidates){
        p.second.incl=z.exactMergedLoss(x,p.second.a,p.second.b);
        p.first=key(p.second);
    }
    return max_element(candidates.begin(),candidates.end(),
      [](const auto& a,const auto& b){return a.first<b.first;})->second;
}
void dfs(const Node& x,bool isRoot=false){
    if(stopped)return;
    if(stats.nodes>=nodeLimit || sec()-searchStart>=timeLimit){stopped=true;return;}
    stats.nodes++;
    if(x.block.size()==1){
        stats.leaves++;
        auto& b=x.block[0];
        auto mid=find(b.begin(),b.end(),n);
        Seq p(mid+1,b.end());p.insert(p.end(),b.begin(),mid);
        if(root->arcs.w[b.back()][b.front()]!=-inf)consider(x,p,true);
        return;
    }
    Relaxation z;
    switch(z.build(x)){
      case Relaxation::STRUCTURAL:stats.structural++;return;
      case Relaxation::BUDGET:stats.budget++;return;
      case Relaxation::MATCH:stats.noMatch++;return;
      default:break;
    }
    if(isRoot){stats.rootUB=z.U;stats.rootSlotPenalty=z.slotCorr;}
    consider(x,z.path(x));consider(x,z.slotPath());
    if(incumbentLo>=0&&z.U<=incumbentLo){stats.pruned++;return;}
    Branch branch=choose(x,z);
    int a=branch.a,b=branch.b;
    bool must=branch.excl>=Infty;
    auto doInclude=[&](){
        bool skip=false;
        if(exactGroupBranch){
            if(branch.incl>=Infty)skip=true;
            else if(incumbentLo>=0){
                L u=exact::ub(H,constant+x.fixedArc+z.arcs.score+z.slots.score-max(branch.incl,-z.slotCorr));
                skip=u<=incumbentLo;
            }
        }
        if(skip)stats.conditionalPruned++;
        else{
            Node inc=include(x,a,b);
            dfs(inc);
        }
    };
    auto doExclude=[&](){
        if(must||stopped)return;
        bool skip=false;
        if(exactGroupBranch&&incumbentLo>=0){
            L u=exact::ub(H,constant+x.fixedArc+z.arcs.score-branch.excl+z.slots.score+z.slotCorr);
            skip=u<=incumbentLo;
        }
        if(skip)stats.conditionalPruned++;
        else{
            Node exc=x;exc.ban[x.block[a].back()].set(x.block[b].front());
            dfs(exc);
        }
    };
    if(conditionalOrder&&branch.incl>branch.excl&&!must){doExclude();if(!stopped)doInclude();}
    else {doInclude();doExclude();}

}
int main2(int argc,char**argv){
    string mode=argc>1?argv[1]:"arc";
    prefixOnly=mode=="prefix";
    useBlockDP=mode!="arc_nodp";
    extraBudgetBound=mode!="arc_nobill";
    exactGroupBranch=mode=="arc_pair"||mode=="arc_pair_top1"||mode=="arc_pair_top3";
    conditionalOrder=mode=="arc_pair_top1"||mode=="arc_pair_top3";
    strongCount=mode=="arc_pair_top1"?1:mode=="arc_pair_top3"?3:0;
    nodeLimit=argc>2?atoll(argv[2]):1000000;
    timeLimit=argc>3?atof(argv[3]):10.;
    int fit=argc>4?atoi(argv[4]):0;
    I64 mu=argc>5?atoll(argv[5]):M;
    AstraTextReader input;
    if(!input.load()||!input.finish()||n<2)throw runtime_error("bad input");
    H=max(1,Q+85000*(n-1));
    int alpha=0;for(int i=0;i<n;i++)if(!job[i].tok)alpha=1;
    c.build(alpha,0,mu,H,min(n,32));graph.build();
    constant=(T/M)*(mu-M)-downward(Z(T/M)*mu*c.C,capB);
    auto head=make_unique<Check>();head->verify({},-inf,false);
    auto dual=make_unique<Check>();
    if(fit>0){
        opt.build(min(10,n),head->arcs);
        opt.lbfgs(fit,.024,sec()+30);
        opt.lbfgs(fit,.002,sec()+30);
        dual->verify(opt.x,-inf,false);
    }
    root=fit>0&&dual->top<head->top?dual.get():head.get();
    Node x;x.ban.resize(n+1);
    for(int i=0;i<=n;i++)x.block.push_back({i});
    searchStart=sec();
    dfs(x,true);
    // For truncated search the root UB is a valid (possibly loose) upper.
    // For completed search, all discarded nodes were proven <= an incumbent
    // lower interval; max feasible leaf upper (and best candidate interval)
    // gives a certified objective enclosure.
    L upper;
    if(stopped)upper=max(stats.rootUB,incumbentLo);
    else if(bestPath.empty())upper=0;
    else{
        I64 X=Q+bestSol.arcs.gain;
        L hi= X ? exact::exponential(X,Q+100000LL*(n-1),
          -Z(bestSol.bill)*500000-Z(capB)*bestSol.arcs.risk,Z(capB)*500000).hi : 0;
        upper=max({stats.largestLeafUpper,incumbentLo,hi});
    }
    cout<<setprecision(16)<<"mode="<<mode<<" n="<<n<<" score="<<(double)bestScore
        <<" lower="<<incumbentLo<<" upper="<<upper<<" root="<<stats.rootUB
        <<" completed="<<!stopped<<" nodes="<<stats.nodes<<" pruned="<<stats.pruned
        <<" structural="<<stats.structural<<" noMatch="<<stats.noMatch<<" budget="<<stats.budget
        <<" leaves="<<stats.leaves<<" candidates="<<stats.candidates<<" updates="<<stats.incUpdates
        <<" slotTightened="<<stats.slotTightened<<" exactGroupTests="<<stats.exactGroupTests<<" conditionalPruned="<<stats.conditionalPruned<<" time="<<sec()-searchStart
        <<" totalTime="<<sec()<<"\n";
    for(int i:bestPath)cout<<i+1<<" ";
    cout<<"\n";
    return 0;
}
}
int main(int argc,char**argv){
    try{return arbitrary::main2(argc,argv);}
    catch(const std::exception& e){std::cerr<<"No certificate: "<<e.what()<<"\n";return 2;}
}
