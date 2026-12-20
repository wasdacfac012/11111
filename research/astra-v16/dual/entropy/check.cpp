#include <array>
#include <iostream>
#include <cassert>
#include <random>
#include <algorithm>
#include <climits>
using namespace std;
using I=__int128_t;
int main(){
 mt19937 gen(927451);
 int tests=0,positive=0,equal=0,strict=0;
 for(int n=1;n<=8;n++)for(int t=0;t<4096;t++){
    int a[8][8]={}; I U=1,V=1;
    for(int i=0;i<n;i++){
        int s=0,z=0;
        for(int j=0;j<n;j++){
            int w=t==0?(i==j):t==1?6:(gen()%100<unsigned(t%89)?1+gen()%6:0);
            a[i][j]=w;s+=w;z+=w*w;
        }
        U*=s*s+3*z;V*=2*(s*s+z);
    }
    I d[256]={1};
    for(int m=1;m<(1<<n);m++){
       int i=__builtin_popcount(m)-1;
       for(int j=m;j;j&=j-1)d[m]+=a[i][__builtin_ctz(j)]*d[m^(j&-j)];
    }
    I p=d[(1<<n)-1],z=p*p*(1ll<<(2*n));
    assert(z<=U&&U<=V);
    ++tests;positive+=(p>0);equal+=p>0&&U==z;strict+=U<V;
 }
 cout<<"PASS seed 927451 n=1..8 cases "<<tests<<" positive "<<positive<<" positive_equal "<<equal<<" strictly_tighter "<<strict<<"\n";
}
