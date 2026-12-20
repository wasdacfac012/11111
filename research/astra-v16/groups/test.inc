using namespace routing;
using namespace horizon;
using namespace horizon::posterior;
int main(){
 mt19937 g(2008390);int tests=0;long long checks=0,walks=0;double err=0;
 for(int rep=0;rep<250;rep++){
   n=3+g()%5;colcount=0;
   fill_n(newbit,n,0ULL);fill_n(due,n,0ULL);
   for(int i=0;i<n;i++){Lo[i]=g()%(i+1);Hi[i]=i+g()%(n-i);}
   assert(init());vector<double> x(n);
   for(int i=0;i<n;i++){
     auto &l=layer[i];l.idx.clear();
     for(int b=0;b<64;b++)if(alive[i]>>b&1)l.idx.push_back(slot[i][b]);
     u[i]=1;
     for(int j=0;j<n;j++)e[i][j]=.25+g()%100/80.;
   }
   for(int t=0;t<n;t++)for(int k=0;k<n;k++)layer[t].back[k]=.5+g()%99/100.;
   temp=1.;exactGroup(x);
   for(int t=n-1;t>=0;t--)for(int q=0;q<ngroup;q++){
      vector<array<double,16>> val(n);
      int sh=4*q;
      int live=(alive[t]>>sh)&15;int hist[Max]{};
      double ratio=-1;
      for(int start:layer[t].idx){
         auto dfs=[&](auto &&self,int k,int last,double prob)->void{
            if(k==n){
               walks++;int m=0;
               for(int i=0;i<n;i++)if(pos[i]/4==q){
                 if(Lo[i]>t&&hist[i]!=1)return;
                 if(hist[i]>1)return;
                 if(Lo[i]<=t&&hist[i])m|=1<<(pos[i]&3);
               }
               val[start][m]+=prob;return;
            }
            auto &l=layer[k];double den=0;
            for(int y=0;y<(int)l.idx.size();y++)den+=e[last][l.idx[y]]*l.back[y];
            for(int y=0;y<(int)l.idx.size();y++){
               int z=l.idx[y];hist[z]++;
               self(self,k+1,z,prob*e[last][z]*l.back[y]/den);hist[z]--;
            }
         };
         dfs(dfs,t+1,start,1.);
         for(int m=0;m<16;m++)if((m&~live)==0&&(pos[start]/4!=q||!(m>>(pos[start]&3)&1))){
           double a=val[start][m],b=exp(-energy[horizon::posterior::index(t,pos[start],q)].p[m]);
           if(a>0&&ratio<0)ratio=b/a;
           double delta=fabs(a*ratio-b);
           if(delta>1.e-5){cerr<<"mismatch "<<rep<<" "<<t<<" "<<q<<" "<<start<<" "<<m<<" "<<a<<" "<<b<<" "<<ratio<<endl;return 3;}
           err=max(err,delta);checks++;
         }
      }
   }
   ++tests;
 }
 cout<<tests<<" models "<<walks<<" walks "<<checks<<" comparisons "<<setprecision(12)<<err<<" maximum error\n";
}
