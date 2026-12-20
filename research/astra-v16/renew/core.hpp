struct Renewal {
 struct Pair { double zero=1,one=0; };
 int n;vector<Pair> mean,prev,cur,reference;
 vector<vector<int>> tab;
 int saturated=0;
 Renewal(int n):n(n),mean(n),prev(n*n),cur(n*n),reference(n),tab(n){}
 void full(){
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)tab[i].push_back(j);
 }
 template<class P>
 void step(bool last,const vector<double>&rho,P transition,int l){
    if(!last){
      vector<int> top(n);vector<double> p(n);
      iota(top.begin(),top.end(),0);l=min(l,n);
      for(int i=0;i<n;i++){
         double sum=0;
         for(int j=0;j<n;j++)sum+=p[j]=transition(i,j);
         if(sum>1.e-280){double v=1./sum;for(double&f:p)f*=v;}
         else fill(p.begin(),p.end(),1./n);
         if(l<n)nth_element(top.begin(),top.begin()+l,top.end(),[&](int a,int b){return p[a]>p[b];});
         for(int y:tab[i]){
            auto m=reference[y],a=prev[y*n+y];
            double z=m.zero-p[y]*m.zero,o=m.one+p[y]*(a.zero-m.one);
            for(int h=0;h<l;h++){
                int j=top[h];if(j==y)continue;
                auto b=prev[j*n+y];
                if(b.zero<0)continue;
                z+=p[j]*(b.zero-m.zero);
                o+=p[j]*(b.one-m.one);
            }
            cur[i*n+y]={clamp(z,0.,1.),clamp(o,0.,1.)};
         }
      }
      cur.swap(prev);
    }else{
      fill(prev.begin(),prev.end(),Pair{-1,0});fill(cur.begin(),cur.end(),Pair{-1,0});
      for(int i=0;i<n;i++)for(int j:tab[i])prev[i*n+j]=Pair{};
    }
    reference=mean;for(int j=0;j<n;j++){
       auto& m=mean[j];auto a=prev[j*n+j];assert(a.zero>=0);
       m.zero-=rho[j]*a.zero;
       m.one+=rho[j]*(a.zero-a.one);
       if(min(m.zero,m.one)<-1e-8||m.zero+m.one>1+1e-8)saturated++;
       m.zero=clamp(m.zero,0.,1.);m.one=clamp(m.one,0.,1.-m.zero);
    }
 }
};
