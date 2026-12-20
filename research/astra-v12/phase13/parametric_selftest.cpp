#include "parametric_assignment.hpp"
#include <algorithm>
#include <chrono>
#include <iostream>
#include <map>
#include <random>
#include <cstdlib>
#include <iomanip>
using namespace std;using namespace paramap;
int caseID=0;long long dynamicCases=0,perms=0,paramCases=0,firstChecks=0,events=0,rayChecks=0,
    stationary=0,unbounded=0,improved=0,aborted=0, brOracles=0,walkOracles=0,brLess=0,brMore=0;
void req(bool b,const char*why){if(!b){cerr<<"FAIL case "<<caseID<<": "<<why<<"\n";exit(2);}}
Z bruteW(const vector<Z>&w,int n){
    vector<int> p(n);iota(p.begin(),p.end(),0);Z best=BAD;
    do{Z z=0;bool ok=true;for(int i=0;i<n;i++){
        auto x=w[i*n+p[i]];if(x==BAD){ok=false;break;}z+=x;
    }if(ok)best=max(best,z);perms++;}while(next_permutation(p.begin(),p.end()));
    return best;
}
vector<Line> bruteLines(const Problem&p){
    vector<int> q(p.n);iota(q.begin(),q.end(),0);
    map<I,I> b;
    do{
        I w=0,c=0;bool ok=true;for(int i=0;i<p.n;i++){
            auto k=i*p.n+q[i];if(p.base[k]==DISABLED){ok=false;break;}
            w+=p.base[k];c+=p.coef[k];
        }
        if(ok&&(!b.count(c)||w>b[c]))b[c]=w;
        perms++;
    }while(next_permutation(q.begin(),q.end()));
    vector<Line> res;for(auto [c,w]:b)res.push_back({w,c});return res;
}
vector<Line> combine(const vector<Line>&a,const vector<Line>&b){
    map<I,I> m;
    for(auto x:a)for(auto y:b){Line c=add(x,y);if(!m.count(c.c)||c.w>m[c.c])m[c.c]=c.w;}
    vector<Line> z;for(auto [c,w]:m)z.push_back({w,c});return z;
}
Line best(const vector<Line>& lines,Ratio r){
    Line ans=lines[0];
    for(auto e:lines)if(e.at(r)>ans.at(r)||(e.at(r)==ans.at(r)&&e.c>ans.c))ans=e;
    return ans;
}
optional<Ratio> nextBrute(const vector<Line>&lines,Line a){
    optional<Ratio> z;
    for(auto e:lines)if(e.c>a.c){
        Ratio r=crossing(a,e);if(!z||r<*z)z=r;
    }
    return z;
}
int main(int argc,char**argv){
    mt19937_64 rng(0xc331ad21ULL);
    int small=argc>1?atoi(argv[1]):700;
    using Clock=chrono::steady_clock;
    for(int k=0;k<small;k++){
        caseID=k;int n=1+rng()%7;vector<Z> w(n*n,BAD);
        Dynamic a(n);
        for(int r=0;r<6;r++){
            if(r==0||rng()%3==0){
                for(int i=0;i<n;i++)for(int j=0;j<n;j++)
                    w[i*n+j]=rng()%5==0&&i!=j?BAD:Z(I(rng()%101)-50)*(k%7==0?(Z(1)<<75):1);
            }else{
                // Arbitrary multi-row decreases, increases and absent edges.
                for(int i=0;i<n;i++)if(rng()%2)for(int j=0;j<n;j++)
                    w[i*n+j]=rng()%5==0&&i!=j?BAD:Z(I(rng()%101)-50)*(k%7==0?(Z(1)<<75):1);
            }
            if(k%11==0&&r==5)for(int j=0;j<n;j++)w[j]=BAD;
            Z truth=bruteW(w,n);
            vector<Z> hint(n);
            for(auto& x:hint)x=Z(I(rng()%101)-50)*(Z(1)<<90);
            bool ok=a.reweight(w,rng()%3==0?&hint:nullptr);
            req(ok==(truth!=BAD),"warm assignment feasibility");
            if(ok)req(a.valid()&&a.score==truth,"warm assignment optimum");
            dynamicCases++;
        }
    }
    for(int k=0;k<small;k++){
        caseID=k;
        int q=1+rng()%2;
        vector<Problem> ps;vector<Line> all{{0,0}};
        for(int a=0;a<q;a++){
            int n=2+rng()%4;
            vector<I>w(n*n),c(n*n);
            I scale=k%13==0?200000000000LL:1;
            I cscale=k%17==0?10000000:1;
            for(int i=0;i<n;i++)for(int j=0;j<n;j++){
                auto z=i*n+j;
                w[z]=rng()%5==0&&i!=j?DISABLED:(I(rng()%21)-10)*scale;
                c[z]=(I(rng()%13)-6+(k%7==0?-5:k%8==0?5:0))*cscale;
            }
            ps.emplace_back(n,w,c);
            all=combine(all,bruteLines(ps.back()));
        }
        auto z0=best(all,{});
        auto first=nextBrute(all,z0);
        Solver s(ps);
        auto out=s.minimize(2000);
        req(out.zero.w==z0.w&&out.zero.c==z0.c,"right derivative at zero");
        if(first){
            if(out.ray)req(!(*first<*out.ray),"dual ray after true breakpoint");
            else req(false,"infinite ray with finite breakpoint");
            rayChecks++;
        }
        if(z0.c>=0){req(out.complete&&!out.unbounded&&out.bestLambda==0&&out.bestInteger==z0.w,"stationary root");stationary++;}
        else{
            I maxc=max_element(all.begin(),all.end(),[](auto x,auto y){return x.c<y.c;})->c;
            if(maxc<0){req(out.complete&&out.unbounded,"unbounded direction");unbounded++;}
            else{
                req(out.complete&&!out.unbounded,"finite minimum completed");
                req(out.hasFirst&&first&&out.first==*first,"exact first breakpoint");
                firstChecks++;
                // Exhaustively enumerate envelope events and true integer
                // optimum, independent of Dinkelbach/assignment oracle.
                Line cur=z0;Ratio at;int e=0;
                while(cur.c<0){
                    auto nxt=nextBrute(all,cur);req(nxt&&at<*nxt,"brute envelope progress");
                    at=*nxt;cur=best(all,at);e++;
                    req(e<int(out.trace.size()),"missing event");
                    req(out.trace[e].lambda==at&&out.trace[e].line.c==cur.c&&
                        out.trace[e].line.w==cur.w,"parametric event exact");
                }
                req(out.continuous==at&&out.events==e,"continuous minimum");
                Z v=min(best(all,Ratio(at.floor(),1)).at(at.floor()),
                        best(all,Ratio(at.ceil(),1)).at(at.ceil()));
                req(out.bestInteger==v&&best(all,Ratio(out.bestLambda,1)).at(out.bestLambda)==v,
                    "integer minimum");
                if(v<z0.w)improved++;
                events+=e;
            }
        }
        for(auto& p:s.problems)req(p.ap.valid(),"final scalar optimal dual");
        Solver sb(ps);
        auto b=sb.minimizeBracket(2000);
        req(b.complete&&b.unbounded==out.unbounded,"bracket finite completion");
        req(b.zero.w==out.zero.w&&b.zero.c==out.zero.c,"bracket root derivative");
        if(!b.unbounded){
            req(b.bestInteger==out.bestInteger,"bracket integer optimum");
            // Continuous minimum may be an interval; compare exact VALUE.
            req(best(all,b.continuous).at(b.continuous)*out.continuous.q==
                best(all,out.continuous).at(out.continuous)*b.continuous.q,
                "bracket continuous optimum");
        }
        for(auto& p:sb.problems)req(p.ap.valid(),"bracket final scalar optimal dual");
        if(z0.c<0&&!b.unbounded){brOracles+=b.oracles;walkOracles+=out.oracles;brLess+=(b.oracles<out.oracles);brMore+=(b.oracles>out.oracles);}
        if(k%7==0){
            Solver t(ps);auto r=t.minimize(2);
            req(best(all,Ratio(r.bestLambda,1)).at(r.bestLambda)==r.bestInteger,"truncated safe integer point");
            if(!r.complete)aborted++;
            Solver tt(ps);auto rb=tt.minimizeBracket(2);
            req(best(all,Ratio(rb.bestLambda,1)).at(rb.bestLambda)==rb.bestInteger,
                "truncated bracket safe integer point");
        }
        paramCases++;
    }
    cout<<"PASS dynamic_reweights="<<dynamicCases<<" parametric_cases="<<paramCases
       <<" brute_permutations="<<perms<<" first_breakpoints="<<firstChecks
       <<" events="<<events<<" ray_checks="<<rayChecks<<" stationary="<<stationary
       <<" unbounded="<<unbounded<<" improved_integer="<<improved<<" incomplete_checked="<<aborted<<"\n";
    cout<<"bracket_oracles="<<brOracles<<" walk_oracles="<<walkOracles<<" bracket_less_cases="<<brLess<<" bracket_more_cases="<<brMore<<"\n";
    int n=argc>2?atoi(argv[2]):500;
    if(n>0){
        vector<Z>w(n*n);
        for(auto& v:w)v=rng()%1000000;
        Dynamic warm(n);req(warm.reweight(w),"benchmark root");
        vector<int> row(n),col(n);
        for(int i=0;i<n;i++)row[i]=rng()%3!=0,col[i]=rng()%2;
        double warmTime=0,coldTime=0;long long loose=0;
        for(int k=0;k<12;k++){
            vector<Z> nw=w;
            // Low-rank cut-like simultaneous changes, including reversals.
            I lam=(k%4==0?100:k%4==1?1000:k%4==2?10000:50000)*(1+k/4);
            for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(row[i]&&!col[j])nw[i*n+j]+=lam;
            auto a=Clock::now();
            req(warm.reweight(nw),"benchmark warm");
            auto b=Clock::now();
            Dynamic cold(n);req(cold.reweight(nw),"benchmark cold");
            auto c=Clock::now();
            req(warm.valid()&&warm.score==cold.score,"benchmark match agreement");
            warmTime+=chrono::duration<double>(b-a).count();coldTime+=chrono::duration<double>(c-b).count();
            loose+=warm.lastLoose;
        }
        cout<<fixed<<setprecision(6)<<"benchmark_n="<<n<<" reweights=12 warm_seconds="<<warmTime
          <<" cold_seconds="<<coldTime<<" loose_rows="<<loose<<" total_rows="<<12*n<<"\n";
    }
}
