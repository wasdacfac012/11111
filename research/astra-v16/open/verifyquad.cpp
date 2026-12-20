// Tiny independent enumeration of the quadratic-to-toll identity.
#include <bits/stdc++.h>
using namespace std;
constexpr int D=40,K=16,N=24;
int n;
struct Cut{int p[K]{};};
struct Potential{
 int m,l[K],at[K][D],axis[D];int id(int a,int i)const{return i==l[a]?n+a:at[a][i];}
 struct Options{float thermal=.48f;}opt;
 struct Cover{Cut flip(Cut q)const{return q;}}dummy,*cover=&dummy;
};
struct Forest{
 struct Node{int task,parent;Cut q;};int start[D],stop[D];vector<Node>node;
};
struct Schedule{
 float gain[D][D]{},base[D]{},debit[D][D]{},linear=0;
 float charge(const Potential&d,const Cut&q,int x)const{
    float z=base[x];for(int j=0;j<d.m;j++)z+=debit[x][d.at[j][q.p[j]]];return z;
 }
};
#include "quad.inc"
int main(){
 mt19937 rng(531828);double err=0;long long checks=0;
 for(int r=0;r<300;r++){
   Potential d;d.m=2+rng()%5;n=0;int states=1;
   for(int a=0;a<d.m;a++){
      d.l[a]=1+rng()%3;
      states*=d.l[a]+1;
      for(int j=0;j<d.l[a];j++)d.axis[n]=a,d.at[a][j]=n++;
   }
   for(int a=0;a<d.m;a++)d.at[a][d.l[a]]=n;
   Schedule f;Quadratic z;z.scale=.24f;
   for(int t=0;t<n+d.m;t++)for(float&v:z.embed[t].w)v=(int(rng()%2001)-1000)*.001f;
   z.install(d,f);
   auto potential=[&](Cut q){
      double out=0;
      for(int i=0;i<Quadratic::C;i++){
         double u=0;for(int a=0;a<d.m;a++)u+=z.embed[d.id(a,q.p[a])].w[i];
         out+=(i&1?1:-1)*u*u;
      }
      return .25*z.scale*out;
   };
   for(int s=0;s<states;s++){
      Cut q;int v=s;
      for(int a=0;a<d.m;a++)q.p[a]=v%(d.l[a]+1),v/=d.l[a]+1;
      for(int a=0;a<d.m;a++)if(q.p[a]<d.l[a]){
          auto h=q;int x=d.at[a][h.p[a]++];
          double diff=potential(q)-potential(h);
          err=max(err,abs(diff-f.charge(d,q,x)));++checks;
      }
   }
 }
 cout<<"instances 300 actions "<<checks<<" max_error "<<err<<"\n";assert(err<1.e-4);
}
