#pragma once
#include <bits/stdc++.h>
namespace posterior {
using namespace std;
// Marginalize an independent sample of three pairwise markings
// conditioned on their union being acyclic.
template<int N> struct Junction{
    float mass[N][N]{},p[N][N]{};
    double fixed[N][N]{};
    vector<double> tail,head;
    int solved=0;
    double logprob=0;
    void enter(int x,int y,double h,double t,bool left,bool right){
       mass[x][y]=h;mass[y][x]=t;
       if(!left){p[x][y]=0;p[y][x]=1;}
       else if(!right){p[x][y]=1;p[y][x]=0;}
       else{
          // Positive support to every available action.
          p[x][y]=(h+1.e-8)/(h+t+2.e-8);
          p[y][x]=(t+1.e-8)/(h+t+2.e-8);
       }
    }
    void boundary(int n){
       for(int x=0;x<n;x++)p[x][n]=1,p[n][x]=0;
       p[n][n]=0;
    }
    double fit(int n,int a,int b,int c,const int*A,const int*B,const int*C){
       int dy=c+1,dx=dy*(b+1),size=dx*(a+1);
       head.assign(size+dx,0.);tail.assign(size+dx,0.);tail[size-1]=1.;
       for(int i=a;i>=0;i--)for(int j=b;j>=0;j--){
          int x=A[i],y=B[j];
          double xy=p[x][y],yx=p[y][x];
          double*t=tail.data()+i*dx+j*dy;
          for(int k=c-(i==a&&j==b);k>=0;k--){
             int z=C[k];
             t[k]=xy*p[x][z]*t[k+dx]+yx*p[y][z]*t[k+dy]+double(p[z][x])*p[z][y]*t[k+1];
          }
       }
       double Z=tail[0];if(Z<1.e-200||!isfinite(Z))return 0;
       head[0]=1./Z;logprob+=log(Z);solved++;
       for(int i=0;i<=a;i++)for(int j=0;j<=b;j++){
          int x=A[i],y=B[j];double xy=p[x][y],yx=p[y][x],u=0,v=0;
          auto*t=tail.data()+i*dx+j*dy;
          auto*h=head.data()+i*dx+j*dy;
          for(int k=0;k<=c;k++)if(h[k]){
             int z=C[k];
             double t1=h[k]*xy*p[x][z],t2=h[k]*yx*p[y][z],t3=h[k]*p[z][x]*p[z][y];
             h[k+dx]+=t1;h[k+dy]+=t2;h[k+1]+=t3;
             u+=t1*t[k+dx];v+=t2*t[k+dy];
             fixed[x][z]+=t1*t[k+dx];fixed[y][z]+=t2*t[k+dy];
             fixed[z][x]+=t3*t[k+1];fixed[z][y]+=t3*t[k+1];
          }
          fixed[x][y]+=u;fixed[y][x]+=v;
       }
       return Z;
    }
    double ratio(int x,int y,int m)const{
       double h=fixed[x][y]/(m-2),v=mass[x][y];
       return log((h+1.e-7)/(v+1.e-7));
    }
};
}
