#include "model.hpp"
#include "positions.hpp"
#include "capacity.hpp"
using namespace capacity;
Model m;
void examine(bool position,const Seq&p,int h){
 const Travel&t=position?timetable:road;
 bool a[Max]{},b[Max]{};int inv[Max];
 IV rows,cols,rem;
 for(int j=0;j<=n;j++)inv[t.root[j]]=j;
 for(int i=h;i<n;i++){
    a[p[i]]=true;b[t.root[position?i:p[i]]]=true;
 }
 if(!position)a[p[h-1]]=b[t.root[n]]=true;
 for(int i=0;i<=n;i++){
    if(a[i]&&b[i])rem.push_back(i);
    else if(a[i])rows.push_back(i);
    else if(b[i])cols.push_back(i);
 }
 int k=rows.size();assert(k==int(cols.size()));
 rows.insert(rows.end(),rem.begin(),rem.end());cols.insert(cols.end(),rem.begin(),rem.end());
 int sz=rows.size();Mat w(sz,VL(sz));
 for(int i=0;i<sz;i++)for(int j=0;j<sz;j++){
    int x=rows[i],y=inv[cols[j]];
    double c=position?slots.ell[x][y]:slots.contact[x][y]-slots.a[x]-slots.b[y];
    w[i][j]=L(clamp(floor(c),0.,1.e12));
 }
 auto f=restore(w,k);
 Assignment exact(sz);exact.solve(w);assert(f.answer==exact.value(w));
 cout<<(position?"position":"contact")<<","<<h<<","<<sz<<","<<k<<","<<f.kept<<","<<f.lower<<","<<f.answer<<"\n";
}
int main(int argc,char**argv){
 if(argc==1){
    mt19937 rng(81239);int trials=0,k0=0,keep=0,weak=0,enumerated=0;L permutations=0;
    for(int t=0;t<2400;t++){
       int z=2+rng()%(t%2?7:49),k=rng()%(z+1);
       Mat w(z,VL(z));
       int bound=(t%3==0?5:100000);
       for(int i=0;i<z;i++)for(int j=0;j<z;j++)w[i][j]=(i==j&&i>=k)?0:rng()%bound;
       auto f=restore(w,k);
       Assignment fresh(z);fresh.solve(w);assert(f.answer==fresh.value(w));
       if(z<=8){
          IV perm(z);iota(perm.begin(),perm.end(),0);L low=INF;
          do{
            L c=0;for(int i=0;i<z;i++)c+=w[i][perm[i]];
            low=min(low,c);++permutations;
          }while(next_permutation(perm.begin(),perm.end()));
          assert(f.answer==low);++enumerated;
       }
       assert(f.lower<=f.answer);
       ++trials;k0+=k;keep+=f.kept;weak+=f.answer>f.lower;
    }
    cout<<"trials "<<trials<<" defects "<<k0<<" tight_paths "<<keep<<" underestimates "<<weak<<" exhaustive_cases "<<enumerated<<" permutations "<<permutations<<" violations 0\n";return 0;
 }
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 Seq p(n);ifstream input(argv[1]);for(int&i:p){input>>i;--i;}
 auto sol=eval(p);assert(sol.bill<=capB);
 m.init(true);
 m.learn(max(1,Q+sol.arcs.gain),double(m.minBill)/(capB*ScaleF)>.988?14.:1.,0);
 slots.init(m,10);
 for(int h:{n/4,n/2,3*n/4}){examine(false,p,h);examine(true,p,h);}
}
