#pragma once
#include <bits/stdc++.h>
namespace posterior{
using namespace std;
template<int N> struct Recent{
    struct Order{
       double a,b;
    };
    Order p[N][N]{};
    using Row=array<double,6>;
    vector<double> tail;
    vector<Row> frame;
    double logprob=0.;
    void enter(int x,int y,double a,double b){
       p[x][y]={a,b};p[y][x]={1-b,1-a};
    }
    void boundary(int n){
       for(int x=0;x<n;x++)enter(x,n,1,1);
    }
    // ABC, ACB, BAC, BCA, CAB, CBA in descending recency.
    double fit(int n,int a,int b,int c,const int*A,const int*B,const int*C){
       int t=c+1,s=t*(b+1),sz=s*(a+1);
       frame.assign(2*s,Row{});tail.resize(sz);
       for(int i=a;i>=0;i--){
          auto now=frame.data()+(i&1)*s,nxt=frame.data()+(!(i&1))*s;
          for(int j=b;j>=0;j--){
             int x=A[i],y=B[j];
             auto ab=p[x][y];
             for(int k=c;k>=0;k--){
                int z=C[k],idx=j*t+k;
                auto&v=now[idx];
                if(x==n&&y==n&&z==n){v.fill(1.);tail[i*s+idx]=1.;continue;}
                auto ac=p[x][z],bc=p[y][z];
                const Row nil{};
                const Row &a0=x<n?nxt[idx]:nil, &b0=y<n?now[idx+t]:nil, &c0=z<n?now[idx+1]:nil;
                v[0]=ab.a*ac.a*a0[0]+(1-ab.a)*bc.a*b0[2]+(1-ac.a)*(1-bc.a)*c0[4];
                v[1]=ab.a*ac.a*a0[1]+(1-ab.a)*bc.b*b0[2]+(1-ac.a)*(1-bc.b)*c0[4];
                v[2]=ab.b*ac.a*a0[0]+(1-ab.b)*bc.a*b0[2]+(1-ac.a)*(1-bc.a)*c0[5];
                v[3]=ab.b*ac.b*a0[0]+(1-ab.b)*bc.a*b0[3]+(1-ac.b)*(1-bc.a)*c0[5];
                v[4]=ab.a*ac.b*a0[1]+(1-ab.a)*bc.b*b0[3]+(1-ac.b)*(1-bc.b)*c0[4];
                v[5]=ab.b*ac.b*a0[1]+(1-ab.b)*bc.b*b0[3]+(1-ac.b)*(1-bc.b)*c0[5];
                tail[i*s+idx]=*max_element(v.begin(),v.end());
             }
          }
       }
       if(tail[0]<1.e-240||!isfinite(tail[0]))return 0.;
       logprob+=log(tail[0]);return tail[0];
    }
};
}
