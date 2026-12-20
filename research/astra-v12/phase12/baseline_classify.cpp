// Input-only selection for the four delivered V11 branches, with repository V10 fallback.
// Reproduces the rule recorded in section VI, except exact threshold for
// the old small branch was unavailable and is conservatively set to n<=18.
#include <bits/stdc++.h>
using namespace std;
int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int n,m;long long initial,B;
    if(!(cin>>n>>initial>>B)||n<1||n>500)return 2;
    long long fixed=0,smith;
    vector<long long>o(n),p(n);
    bool flat=true;
    for(int i=0;i<n;i++){
        double q;long long f;cin>>q>>o[i]>>p[i]>>f;
        fixed+=initial*p[i]+o[i]*f;
        flat &= o[0]*p[i]==o[i]*p[0];
    }
    string v;for(int i=0;i<2*n*n;i++)cin>>v;
    cin>>m;vector<vector<int>> pre(n),post(n);
    for(int k=0;k<m;k++){
        int a,b;cin>>a>>b;--a;--b;pre[b].push_back(a);post[a].push_back(b);
    }
    vector<int> lo(n),hi(n),deg(n),topo;
    bool allwindow=true;
    for(int i=0;i<n;i++){
        cin>>lo[i]>>hi[i];--lo[i];--hi[i];
        allwindow &= lo[i]==0&&hi[i]==n-1;
        deg[i]=pre[i].size();if(!deg[i])topo.push_back(i);
    }
    if(!cin)return 2;
    vector<bitset<500>>anc(n),des(n);
    for(int k=0;k<n;k++){
        if(k>=int(topo.size()))return 2;
        int u=topo[k];lo[u]=max(lo[u],int(anc[u].count()));
        for(int b:post[u]){
            anc[b]|=anc[u];anc[b].set(u);lo[b]=max(lo[b],lo[u]+1);
            if(!--deg[b])topo.push_back(b);
        }
    }
    for(int k=n-1;k>=0;k--){
        int u=topo[k];hi[u]=min(hi[u],n-1-int(des[u].count()));
        if(lo[u]>hi[u])return 2;
        for(int a:pre[u]){
            des[a]|=des[u];des[a].set(u);hi[a]=min(hi[a],hi[u]-1);
        }
    }
    long long volume=0;int maxactive=0;vector<int> delta(n+1);
    for(int i=0;i<n;i++){
        volume+=hi[i]-lo[i]+1;delta[lo[i]]++;delta[hi[i]+1]--;
    }
    for(int i=0,s=0;i<n;i++)maxactive=max(maxactive,s+=delta[i]);
    smith=fixed;
    for(int a=0;a<n;a++)for(int b=0;b<a;b++)smith+=min(o[a]*p[b],o[b]*p[a]);
    vector<int> prev(n,-1),next(n,-1),mark(n);
    auto augment=[&](auto&& self,int u,int k)->bool{
        if(mark[u]==k)return false;mark[u]=k;
        for(int v:post[u])if(prev[v]==-1){prev[v]=u;return true;}
        for(int v:post[u])if(self(self,prev[v],k)){prev[v]=u;return true;}
        return false;
    };
    for(int k=0;k<n;k++)augment(augment,topo[k],k+1);
    for(int u=0;u<n;u++)if(prev[u]>=0)next[prev[u]]=u;
    int chains=0,longest=0;
    for(int u:topo)if(prev[u]<0){
        ++chains;int len=0;
        for(int v=u;v>=0;v=next[v])++len;
        longest=max(longest,len);
    }
    double span=double(volume)/(double(n)*n), ratio=double(smith)/B;
    string branch="v10repo";
    if(n<=18)branch="v10repo";
    else if(flat)branch="flat";
    else if(!m&&allwindow)branch="free";
    else if(m&&n>=100&&span>.28&&chains>=2&&chains<=16&&longest<=121&&ratio<.976)branch="lattice";
    else if(m&&ratio>=.996&&maxactive>64)branch="tight";
    cout<<branch<<" "<<span<<" "<<chains<<" "<<longest<<" "<<ratio<<" "<<maxactive<<"\n";
}
