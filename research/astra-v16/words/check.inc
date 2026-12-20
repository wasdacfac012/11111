int main(){
 mt19937 g(108459);
 int tests=0;long long legal=0,raw=0,patterns=0;
 double err=0;
 auto m=make_unique<Wave>();
 for(int rep=0;rep<180;rep++){
    n=3+g()%5;
    m->cutoff=1e6;m->tau=1;m->eta=1;
    for(int i=0;i<n;i++){
       m->price[i]=log(.5+.001*(g()%1000));m->minPen[i]=0;
       for(int j=0;j<n;j++){
          m->expt[i][j]=.25+.001*(g()%1000);m->pen[i][j]=0;
          m->arcK[i][j]=m->arcT[j][i]=i==j?0:.01+.001*(g()%1000);
       }
    }
    m->chooseWords();
    if(rep%2==0){
       for(auto it=m->selected.begin();it!=m->selected.end();)
          if(g()%4==0)it=m->selected.erase(it);else ++it;
       m->dictionary(m->selected);
    }
    patterns+=m->selected.size();assert(m->fb(true,0));
    double prob=0,marg[12]{},edges[12][12]{};
    int p[12];
    auto dfs=[&](auto&&self,int k,int last,double w)->void{
       raw++;
       if(k==n){
         prob+=w;legal++;
         for(int t=0;t<n;t++){marg[p[t]]+=w;if(t)edges[p[t-1]][p[t]]+=w;}
         return;
       }
       for(int i=0;i<n;i++)if(i!=last){
          p[k]=i;bool ok=true;
          for(auto &word:m->selected)if(int(word.size())<=k+1&&equal(word.begin(),word.end(),p+k+1-word.size())){ok=false;break;}
          if(ok)self(self,k+1,i,w*(k?m->arcK[last][i]:1)*m->expt[k][i]*exp(m->price[i]));
       }
    };
    dfs(dfs,0,n,1.);
    err=max(err,abs(log(prob)-accumulate(m->price,m->price+n,0.)-m->objective));
    for(int i=0;i<n;i++){
      err=max(err,abs(marg[i]/prob-m->occ[i]));
      for(int j=0;j<n;j++){
        double z=m->adjustPair[i][j];
        for(int t=1;t<n;t++)z+=m->fo[t-1][i]*m->arcK[i][j]*m->expt[t][j]*m->zPrice[j]*m->ba[t][j]/m->factor[t];
        err=max(err,abs(z-edges[i][j]/prob));
      }
    }
    ++tests;
 }
 cout<<tests<<" tests "<<raw<<" nodes "<<legal<<" words "<<patterns<<" exclusions max absolute error "<<setprecision(14)<<err<<endl;
 return err>1.e-8;
}
