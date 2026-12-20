#pragma once
using Switch=pair<int,int>;
struct Union{
 vector<int>a;int parts;
 Union(int n):a(n,-1),parts(n){}
 int root(int i){return a[i]<0?i:a[i]=root(a[i]);}
 bool merge(int u,int v){
   int i=root(u),j=root(v);if(i==j)return false;
   if(a[i]>a[j])swap(i,j);
   --parts;a[i]+=a[j];a[j]=i;return true;
 }
};
// Minimum additive cost of a single cycle over disjoint outgoing switches.
template<class Cost>
vector<int> connect(vector<int>next,const vector<Switch>&pool,Cost cost){
 const int n=next.size();Union u(n);
 struct Edge{double w;int x,y;};vector<Edge> e;
 for(auto [x,y]:pool){
    double v=(cost(x,next[y])-cost(x,next[x]))+(cost(y,next[x])-cost(y,next[y]));
    if(v<0)swap(next[x],next[y]);
    e.push_back({abs(v),x,y});
 }
 for(int i=0;i<n;i++)u.merge(i,next[i]);
 sort(e.begin(),e.end(),[](const Edge&x,const Edge&y){return x.w<y.w;});
 for(auto [w,x,y]:e)if(u.merge(x,y))swap(next[x],next[y]);
 if(u.parts>1)next.clear();
 return next;
}
