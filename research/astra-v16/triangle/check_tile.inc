using namespace fused_part3::routing;
using namespace fused_part3::routing::transport;
int main(){
 mt19937 rnd(190783);int states=0,tests=0;long long strings=0;
 double error=0;
 for(int rep=0;rep<480;rep++){
   auto d=make_unique<Potential>();
   d->m=3;n=0;
   for(int a=0;a<3;a++){
     d->l[a]=1+rnd()%4;
     for(int j=0;j<d->l[a];j++){d->at[a][j]=n;d->axis[n++]=a;}
   }
   for(int a=0;a<3;a++){
      d->at[a][d->l[a]]=n;
      for(int j=0;j<d->l[a];j++)d->after[d->at[a][j]]=d->at[a][j+1];
   }
   for(int x=0;x<n;x++){
      for(int y=0;y<n;y++){
         d->bonus[x][y]=(rnd()%89)*.03125f;
         d->tau[x][y]=(rnd()%95)*.03125f;
      }
      for(int a=0;a<3;a++)for(int j=0;j<=d->l[a];j++){
         d->group[a][j]=j;d->vertex[x][a].phi[j]=(int(rnd()%11)-5)*.03125f;
      }
   }
   auto tile=TripleField::correction(*d,0,1,2);
   for(int i=0;i<=d->l[0];i++)for(int j=0;j<=d->l[1];j++)for(int k=0;k<=d->l[2];k++){
      int p[3]{i,j,k};
      double values[8]{};
      for(int mask:{3,5,6,7}){
         auto dfs=[&](auto &&self,int last)->double{
            double ans=-1.e12;
            for(int a=0;a<3;a++)if((mask>>a&1)&&p[a]<d->l[a]){
               int x=d->at[a][p[a]];
               double r=last==n?0:d->bonus[last][x]*((mask==7&&d->axis[last]==a)?2:1);
               for(int z=0;z<3;z++)if((mask>>z&1)&&z!=a)
                 r+=d->vertex[x][z].phi[p[z]]-d->tau[x][d->at[z][p[z]]];
               ++p[a];ans=max(ans,r+self(self,x));--p[a];
            }
            if(ans< -1.e10){++strings;return 0;}
            return ans;
         };
         values[mask]=dfs(dfs,n);
      }
      double exp=values[7]-values[3]-values[5]-values[6];
      assert(exp<=1e-8);error=max(error,abs(exp-tile.value[tile.id(i,j,k)]));++states;
   }
   ++tests;
 }
 cout<<tests<<" models "<<states<<" states "<<strings<<" sequences max error "<<error<<endl;
 return error>1.e-7;
}
