#include "incremental_assignment.hpp"
#include <chrono>
#include <iostream>
#include <random>
#include <iomanip>
#include <cstdlib>
using namespace std;
using namespace astra_inc;

static long long checked=0;
void require(bool ok,const char* msg){if(!ok){cerr<<"FAIL "<<msg<<"\n";exit(1);}}
I64 brute(const Assignment& a, int x=-1,int y=-1) {
    vector<int> cols=a.cols;
    sort(cols.begin(),cols.end());
    I64 best=FORBIDDEN;
    do {
        I64 sum=0;
        bool good=true;
        for(int k=0;k<a.size();k++) {
            int i=a.rows[k],j=cols[k];
            if((i==x && j!=y)||a.weight(i,j)==FORBIDDEN){good=false;break;}
            sum+=a.weight(i,j);
        }
        if(good)best=max(best,sum);
    }while(next_permutation(cols.begin(),cols.end()));
    return best;
}
bool exists_brute(const Matrix& w) {
    vector<int> c(w.n);iota(c.begin(),c.end(),0);
    do {
        bool good=true;
        for(int i=0;i<w.n;i++)if(w(i,c[i])==FORBIDDEN){good=false;break;}
        if(good)return true;
    }while(next_permutation(c.begin(),c.end()));
    return false;
}
void check_all(Assignment a,bool explicit_brute) {
    int m=a.size();
    vector<Tree> rt, ft;
    for(int i:a.rows)rt.push_back(a.reverse(i));
    for(int j:a.cols)ft.push_back(a.forward(j));
    for(int i=0;i<m;i++)for(int j=0;j<m;j++){
        int x=a.rows[i],y=a.cols[j];
        I64 l1=a.penalty(x,y,rt[i]),l2=a.penalty(x,y,ft[j]);
        require(l1==l2,"reverse/forward penalty disagreement");
        Assignment expected=a;
        expected.rows.erase(expected.rows.begin()+i);
        expected.cols.erase(expected.cols.begin()+j);
        bool feasible = a.weight(x,y)!=FORBIDDEN&&expected.solve_remaining();
        require((l1<INF)==feasible,"conditional existence disagreement");
        if(explicit_brute){
            I64 val=brute(a,x,y);
            require((val!=FORBIDDEN)==feasible,"brute feasibility");
            if(feasible)require(val==expected.score+a.weight(x,y),"brute forced value");
        }
        for(const Tree& t:{rt[i],ft[j]}){
            Assignment b=a;
            require(b.force(x,y,t)==feasible,"force feasibility");
            if(feasible){
                require(b.valid(),"inherited matching/dual validity");
                require(b.score==expected.score,"inherited score");
                require(a.score-b.score-a.weight(x,y)==l1,"exact opportunity loss");
            }
        }
        checked++;
    }
}
int main(int argc,char**argv){
    mt19937_64 gen(0x1947afbcULL);
    int small=argc>1?atoi(argv[1]):1500;
    int medium=argc>2?atoi(argv[2]):350;
    int fail=0,totalSmallSuccess=0,totalMedium=0,rowcases=0;
    for(int repeat=0;repeat<small;repeat++) {
        int n=1+gen()%8;
        auto w=make_shared<Matrix>(n);
        int density=20+gen()%81;
        I64 scale=(repeat%7==0)?MAX_WEIGHT/50:1;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            if(int(gen()%100)<density)
                (*w)(i,j)=(repeat%3==0?I64(gen()%5)-2:I64(gen()%101)-50)*scale;
        if(repeat%3!=0){
            vector<int> c(n);iota(c.begin(),c.end(),0);shuffle(c.begin(),c.end(),gen);
            for(int i=0;i<n;i++)(*w)(i,c[i])=(I64(gen()%101)-50)*scale;
        }
        Assignment a;
        bool ok=a.solve(w);
        require(ok==exists_brute(*w),"root feasibility");
        if(!ok){fail++;continue;}
        totalSmallSuccess++;
        require(a.valid(),"root valid");
        require(a.score==brute(a),"brute root score");
        Assignment from;
        require(from.init(w,a.mate,a.u,a.v)&&from.score==a.score,"import dual");
        check_all(a,true);
        while(a.size()){
            int i=a.rows[gen()%a.size()];
            if(gen()%2==0){
                auto nw=vector<I64>(n,FORBIDDEN);
                for(int j:a.cols)if(gen()%4!=0)nw[j]=(I64(gen()%101)-50)*scale;
                auto t=a.reverse(i);Assignment fresh=a;
                fresh.overlay_row=i;fresh.overlay=nw;
                bool expected=fresh.solve_remaining();
                require(a.condition_row(i,nw,t)==expected,"single-row feasibility");
                if(expected){
                    require(a.valid()&&a.score==fresh.score,"single-row score/dual");
                    require(a.score==brute(a),"single-row brute");
                    if(n<=5)check_all(a,true);
                }
                rowcases++;
            }
            auto r=a.reverse(i);
            vector<int> good;
            for(int j:a.cols)if(a.penalty(i,j,r)<INF)good.push_back(j);
            int j=good[gen()%good.size()];
            if(gen()&1)require(a.force(i,j,r),"reverse path");
            else {auto t=a.forward(j);require(a.force(i,j,t),"forward path");}
            require(a.valid(),"nested conditional dual validity");
            require(a.score==brute(a),"brute nested score");
            if(a.size()<=4)check_all(a,true);
        }
    }
    for(int repeat=0;repeat<medium;repeat++){
        int n=9+gen()%70;
        auto w=make_shared<Matrix>(n);
        I64 scale=repeat%4==0?MAX_WEIGHT/1000:1;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            if(i==j||int(gen()%100)<20+repeat%80)(*w)(i,j)=(I64(gen()%2001)-1000)*scale;
        Assignment a;require(a.solve(w),"dense complete feasibility");
        totalMedium++;
        if(repeat%13==0 && n<30)check_all(a,false);
        while(a.size()){
            int i=a.rows[gen()%a.size()];
            if(gen()%2==0){
                auto nw=vector<I64>(n,FORBIDDEN);
                for(int j:a.cols)if(gen()%4!=0)nw[j]=(I64(gen()%2001)-1000)*scale;
                Assignment fresh=a;fresh.overlay_row=i;fresh.overlay=nw;
                bool expected=fresh.solve_remaining();
                require(a.condition_row(i,nw)==expected,"medium single-row feasibility");
                if(expected)require(a.valid()&&a.score==fresh.score,"medium single-row score/dual");
                rowcases++;
            }
            auto r=a.reverse(i);
            vector<int> good;
            for(int j:a.cols)if(a.penalty(i,j,r)<INF)good.push_back(j);
            int j=good[gen()%good.size()];
            auto t=a.forward(j);
            I64 l=a.penalty(i,j,t);
            require(l==a.penalty(i,j,r),"nested reverse/forward penalty");
            require(a.force(i,j,gen()%2?r:t),"nested force");
            require(a.valid(),"nested validity");
            Assignment fresh=a;
            require(fresh.solve_remaining()&&fresh.score==a.score,"nested fresh solve");
            checked++;
        }
    }
    // Deliberately import valid duals with large disconnected-component
    // gauges; single-row replacement forces a long reduced-distance cycle,
    // causing inherited potentials outside the normal range. Canonical
    // shortest-path normalization must recover a bounded dual exactly.
    {
        auto w=make_shared<Matrix>(4);
        for(int i=0;i<4;i++)(*w)(i,i)=0;
        (*w)(1,0)=0;
        vector<int> mate={0,1,2,3};
        I64 p=POT_LIMIT-100;
        vector<I64> u={-p,p,-p,p},v={p,-p,p,-p};
        Assignment a;
        require(a.init(w,mate,u,v),"import disconnected dual");
        vector<I64> nw(4,FORBIDDEN);nw[1]=1;
        require(a.condition_row(0,nw),"gauge-extreme row replacement");
        require(a.valid()&&a.score==1&&a.mate[0]==1&&a.mate[1]==0,"canonical normalization");
        a.normalize_dual();
        require(a.valid()&&a.score==1,"manual normalization");
        rowcases++;
    }
    cout<<"small_instances="<<small<<" feasible="<<totalSmallSuccess<<" infeasible="<<fail
        <<" medium_instances="<<totalMedium<<" conditional_cases="<<checked<<" row_reopt_cases="<<rowcases<<" status=PASS\n";
    // Single-thread path benchmark, same fixed choices generated by exact penalty.
    int n=argc>3?atoi(argv[3]):500;
    if(n>0){
        auto w=make_shared<Matrix>(n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)(*w)(i,j)=I64(gen()%10000000)-5000000;
        using Clock=chrono::steady_clock;
        auto start=Clock::now();
        Assignment a;require(a.solve(w),"benchmark root");
        auto st=Clock::now();double root=chrono::duration<double>(st-start).count();
        while(a.size()){
            int i=a.rows[gen()%a.size()];
            auto t=a.reverse(i);
            I64 best=INF;
            int j=-1;
            for(int col:a.cols){
                I64 l=a.penalty(i,col,t);
                if(l<best)best=l,j=col;
            }
            // Force a suboptimal choice regularly to exercise nontrivial flips.
            if(a.size()>1 && gen()%3==0)j=a.cols[gen()%a.size()];
            require(a.force(i,j,t),"benchmark force");
        }
        cout<<fixed<<setprecision(6)<<"benchmark_n="<<n<<" root_seconds="<<root
            <<" incremental_path_seconds="<<chrono::duration<double>(Clock::now()-st).count()<<"\n";
    }
}
