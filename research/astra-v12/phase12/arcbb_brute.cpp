// Independent enumerator for development stress instances, no shared matcher.
// Exact feasibility and integer (gain/risk/bill); long-double score ranking.
#include <bits/stdc++.h>
using namespace std;
using L=long long;
int n,Lw[24],Hw[24],q[24],o[24],p[24],f[24],g[24][24],r[24][24],pre[24];
L cap,base,Q,leaves=0,nodes=0;
int path[24],bestp[24];
long double best=-1;
L bG=0,bR=0,bC=0;
long double limit=20;
chrono::steady_clock::time_point st;
bool stopped=false;
int parse_milli(string s){int x=0,z=0,h=0;bool dot=false;for(char c:s)if(c=='.')dot=true;else if(!dot)x=x*10+c-'0';else if(h<3)z=z*10+c-'0',++h;while(h++<3)z*=10;return x*1000+z;}
void dfs(int k,int mask,L tok,L bill,L G,L R){
    if(stopped)return;
    if((++nodes&16383)==0&&chrono::duration<double>(chrono::steady_clock::now()-st).count()>limit){stopped=true;return;}
    if(k==n){
        leaves++;
        long double val=100.L*(Q+G)/(Q+100000.L*(n-1))*expl(-(long double)bill/cap-(long double)R/500000);
        if(val>best){best=val;copy(path,path+n,bestp);bG=G;bR=R;bC=bill;}
        return;
    }
    // Every already-overdue unvisited task makes this prefix infeasible.
    for(int i=0;i<n;i++)if(!(mask>>i&1)&&Hw[i]<k)return;
    for(int j=0;j<n;j++)if(!(mask>>j&1)&&Lw[j]<=k&&k<=Hw[j]&&!(pre[j]&~mask)){
        L C=bill+tok*p[j];if(C>cap)continue;
        path[k]=j;
        dfs(k+1,mask|(1<<j),tok+o[j],C,G+(k?g[path[k-1]][j]:0),R+(k?r[path[k-1]][j]:0));
    }
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int init;cin>>n>>init>>cap;if(n>23||n<2)return 1;
    if(argc>1)limit=atof(argv[1]);
    string s;
    for(int i=0;i<n;i++){cin>>s>>o[i]>>p[i]>>f[i];q[i]=parse_milli(s);Q+=q[i];base+=L(init)*p[i]+L(o[i])*f[i];}
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>s,g[i][j]=parse_milli(s);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>s,r[i][j]=parse_milli(s);
    int m;cin>>m;for(int i=0,a,b;i<m;i++){cin>>a>>b;pre[b-1]|=1<<(a-1);}
    for(int i=0;i<n;i++){cin>>Lw[i]>>Hw[i];--Lw[i];--Hw[i];}
    st=chrono::steady_clock::now();dfs(0,0,0,base,0,0);
    cout<<setprecision(18)<<(double)best<<" "<<leaves<<" "<<nodes<<" "<<!stopped<<" "<<bG<<" "<<bR<<" "<<bC<<"\n";
    for(int i=0;i<n;i++)cout<<bestp[i]+1<<" ";
    cout<<"\n";
}
