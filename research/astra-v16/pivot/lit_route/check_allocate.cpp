#include "allocate.hpp"
#include <random>
#include <iostream>
using namespace online_allocation;
int main(){
    std::mt19937 rng(100951);
    auto point=[&](){return (1.+rng()%1000)/1000.;};
    for(int k=0;k<500;k++){
        Tracker a,b;
        if(target(a,b,2.,.2))return 1;
        for(int j=0;j<7;j++){
            a.add(point(),100,100+(k%5?point():0));
            b.add(point(),100,100+(k%7?point():0));
        }
        double R=point(),d=R*point();
        auto p=target(a,b,R,d);
        if(!p){if(a.slope()+b.slope()>0)return 2;continue;}
        auto f=[&](double x){
            return a.slope()*std::log1p(x/(a.t+a.tau))
                 + b.slope()*std::log1p((R-x)/(b.t+b.tau));
        };
        if(*p>R||(*p>0&&*p<d)||f(*p)+1e-12<f(0))return 3;
        for(int i=0;i<=1000;++i)if(f(*p)+1e-12<f(d+(R-d)*i/1000))return 4;
    }
    std::cout<<"allocation_cases=500 errors=0\n";
}
