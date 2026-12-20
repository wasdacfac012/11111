// Diagnostic / reusable exact integer directional oracle.
// Input: n int32 followed by A and D signed int64 arrays.
// Optional coef file: same A/D dimensions, no header. "segment" generates
// the strongest rank-transition cut from an optimal AP pair.
#include "parametric_assignment.hpp"
#include "../phase12/rank_transition_cut.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
using namespace std;
using namespace paramap;
using Clock=std::chrono::steady_clock;
void read(istream& f,vector<I>& z){
    f.read(reinterpret_cast<char*>(z.data()),z.size()*sizeof(I));
    if(!f)throw runtime_error("short matrix file");
}
int main(int argc,char**argv){
    if(argc<3)return 2;
    auto started=Clock::now();
    auto seconds=[&](){return chrono::duration<double>(Clock::now()-started).count();};
    try{
        ifstream f(argv[1],ios::binary);int32_t n=0;
        f.read(reinterpret_cast<char*>(&n),sizeof(n));
        if(n<1||n>500)return 3;
        const int m=n+1;
        vector<I>A(m*m),D(n*n),ca(A.size()),cd(D.size());read(f,A);read(f,D);
        int violation=0;
        auto setupStart=seconds();
        if(string(argv[2])=="segment"){
            Problem a(m,A,ca),d(n,D,cd);
            a.evaluate({});d.evaluate({});
            if(a.ap.mate[n]==n)throw runtime_error("dummy self");
            auto c=rankcuts::integralSegments(a.ap.mate,d.ap.mate);
            vector<int> z(n+1),h(n),q(n);
            for(int i=0;i<n;i++)if(c.s[i])z[d.ap.mate[i]]=1;
            for(int t=0;t<n;t++)h[t]=z[t]>z[t+1];
            for(int t=0;t<n;t++)q[t]=h[t]-(t?h[t-1]:0);
            for(int i=0;i<n;i++)if(c.s[i]){
                for(int j=0;j<m;j++)ca[i*m+j]=(j==n||!c.s[j]);
                for(int t=0;t<n;t++)cd[i*n+t]=-q[t];
            }
            violation=c.strongest;
            // Cheap identity check independent of cut separator score.
            I slack=0;
            for(int i=0;i<m;i++)slack+=ca[i*m+a.ap.mate[i]];
            for(int i=0;i<n;i++)slack+=cd[i*n+d.ap.mate[i]];
            if(slack!=-violation)throw runtime_error("cut slack mismatch");
        }else{
            ifstream g(argv[2],ios::binary);read(g,ca);read(g,cd);
        }
        vector<Problem> ps;ps.emplace_back(m,move(A),move(ca));ps.emplace_back(n,move(D),move(cd));
        Solver s(move(ps));double setupSeconds=seconds()-setupStart;auto start=Clock::now();
        double limit=argc>=6?atof(argv[5]):10.0;
        auto stop=[&](){return chrono::duration<double>(Clock::now()-start).count()>limit;};
        int cap=argc>=5?atoi(argv[4]):1000;
        bool walk=argc>=4&&string(argv[3])=="walk";
        auto r=walk?s.minimize(cap,stop):s.minimizeBracket(cap,stop);
        long long loose=0,rows=0,faces=0,maxslope=0;
        for(auto&p:s.problems){
            if(!p.ap.valid())throw runtime_error("invalid final dual");
            loose+=p.ap.totalLoose+p.face.totalLoose;rows+=p.ap.totalRows+p.face.totalRows;
            faces+=p.faceSolves;maxslope+=p.allSlopeSolves;
        }
        cout<<"n="<<n<<" mode="<<(walk?"walk":"bracket")<<" root="<<r.zero.w<<" violation="<<violation
            <<" right_derivative="<<r.zero.c<<" complete="<<r.complete<<" unbounded="<<r.unbounded
            <<" integer_price="<<r.bestLambda<<" best_integer="<<show(r.bestInteger)
            <<" reduction="<<show(Z(r.zero.w)-r.bestInteger)<<" optimal_lambda="<<r.continuous.p<<"/"<<r.continuous.q
            <<" first="<<(r.hasFirst?to_string(r.first.p)+"/"+to_string(r.first.q):"-")
            <<" ray="<<(r.ray?to_string(r.ray->p)+"/"+to_string(r.ray->q):"-")
            <<" paired_oracles="<<r.oracles<<" face_oracles="<<faces<<" maxslope_oracles="<<maxslope
            <<" objective_events="<<r.events<<" loose_rows="<<loose<<" all_rows="<<rows
            <<fixed<<setprecision(6)<<" solve_seconds="<<chrono::duration<double>(Clock::now()-start).count()
            <<" setup_seconds="<<setupSeconds<<" total_seconds="<<seconds()<<"\n";
        if(r.unbounded)return 6;
    }catch(const exception&e){cerr<<e.what()<<"\n";return 5;}
}
