#define CERTIFY_K
#include "stab.cpp"
#undef main
namespace rot{
long long legal[13];
void inspect(const Cyc&c,const Cyc&d,Cyc*e=nullptr){
  const Cyc* a[]={&c,&d,e};int k=0;
  int r[K],b[K];Link f;
  for(auto l:a)if(l)for(int i=0;i<l->l;i++){
    r[k]=l->idx[i];b[k]=l->idx[(i+1)%l->l];f=f+dl[r[k]][b[k]];++k;
  }
  long double save=gain;gain=0;
  if(check(r,b,k,f,true))++tot;gain=save;
}
void merge2(int k,int l){
 auto &A=bin[k],&B=bin[l];
 sort(A.begin(),A.end());if(k!=l)sort(B.begin(),B.end());
 for(int i=0;i<int(A.size());i++)for(int j=k==l?i+1:0;j<int(B.size());j++){
   if(A[i].val+B[j].val<=0)break;
   if(!testonly&&timeout())return;
   inspect(A[i],B[j]);
 }
}
void merge3(){
 auto&A=bin[3],&B=bin[2];
 sort(A.begin(),A.end());sort(B.begin(),B.end());
 for(auto&x:A)for(int i=0;i+1<int(B.size());i++){
    if(x.val+B[i].val+B[i+1].val<=0)break;
    for(int j=i+1;j<int(B.size());j++){
       if(x.val+B[i].val+B[j].val<=0)break;
       if(!testonly&&timeout())return;
       inspect(x,B[i],&B[j]);
    }
 }
}
void go(){
  initialize();best=order;win=base;gain=0;
  int finished=0;
  for(int l=2;l<=min(7,n+1)&&!stop;l++){
     suffix(l);if(stop)break;
     if((l&1))search(l,0,false);
     if(l==4){
       search(2,-top(2),true);
       if(!stop)merge2(2,2);
     }
     if(l==6){
       search(3,-top(3),true);if(!stop)merge2(3,3);
       if(!stop)search(2,-top(4),true);
       if(!stop)search(4,-top(2),true);
       if(!stop)merge2(2,4);
     }
     if(l==7&&!stop){
       search(2,-top(2)-top(3),true);
       if(!stop)search(3,-2*top(2),true);
       if(!stop)merge3();
     }
     if(!stop){finished=l;legal[l]=tot;}
  }
  cerr<<" complete_k="<<finished<<" positive_legal="<<tot<<" checked="<<checked;
  if(!testonly)return;
  long long seen=0,z=0;
  Seq y(n);iota(y.begin(),y.end(),0);
  int s[N];s[n]=0;for(int i=0;i<n;i++)s[order[i]]=i+1;
  do{
    int p=n,j=0;
    for(int u:y){j+=s[p]+1!=s[u];p=u;}
    j+=s[p]!=n;++seen;
    if(j>7)continue;
    auto sol=eval(y);
    if(sol.bill>capB)continue;
    auto d=sol.arcs-base.arcs;
    if(500000LL*d.gain>I64(H)*d.risk)++z;
  }while(next_permutation(y.begin(),y.end()));
  if(z!=tot){cerr<<" brutepos="<<z;abort();}
  cerr<<" verified="<<seen<<" positive="<<z;
}
}
int main(int argc,char**argv){
 using namespace eject;
 AstraTextReader in;if(argc!=3||!in.load()||!in.finish())return 2;
 order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
 base=eval(order);if(base.bill>capB)return 3;
 deadline=atof(argv[2]);rot::testonly=string(argv[2])=="test";
 if(flat||rot::testonly)rot::go();else cerr<<" not_flat=1";
 for(int i:order)cout<<i+1<<" ";cout<<"\n";
 cerr<<fixed<<setprecision(12)<<" anchor="<<utility(base)<<" t="<<sec()<<"\n";
}
