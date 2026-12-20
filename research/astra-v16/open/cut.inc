    // Uses a globally nested cut for all tasks. No prefix path input.
    void orderCut(double stop){
       int B=max(2,int(ceil(cbrt(double(n)))));
       linecut::Model energy(n,B);
       const double S=1000000.;
       vector<int> count(B);
       vector<double> probability(n*n),bucket(n*B);
       for(int t=0;t<n;t++){
          int b=t*B/n;count[b]++;
          double tot=0;for(int x=0;x<n;x++)tot+=fo[t][x]*ba[t][x];
          for(int x=0;x<n;x++){
             double p=fo[t][x]*ba[t][x]/max(tot,1.e-100);
             probability[t*n+x]=p;bucket[x*B+b]+=p;
          }
       }
       for(int x=0;x<n;x++){
          for(int b=0;b<B;b++)energy.data[x*B+b]=llround(-S*log(max(1.e-20,bucket[x*B+b])));
          for(int y=0;y<n;y++)if(pairmass[x][y]>0)
              energy.link.push_back({x,y,llround(S*pairmass[x][y])});
       }
       vector<I64> price(B),bestPrice;
       vector<int> q,best;
       I64 gap=0,peak=-(1LL<<60);
       int steps=0;
       for(int iter=0;iter<4;iter++){
          if(sec()>=stop)break;
          I64 dual=energy.solve(price,q);steps++;
          vector<int> usage(B);
          for(int b:q)usage[b]++;
          for(int b=0;b<B;b++)dual-=price[b]*count[b];
          if(dual>peak){
             peak=dual;best=q;bestPrice=price;gap=0;
             for(int b=0;b<B;b++)gap+=abs(usage[b]-count[b]);
          }
          for(int b=0;b<B;b++)price[b]+=llround(S*(usage[b]-count[b])/sqrt(double(iter+1))/count[b]);
       }
       if(best.empty())return;
       vector<double> delta(n*B);
       for(int x=0;x<n;x++)for(int b=0;b<B;b++)delta[x*B+b]=bestPrice[b]/S;
       auto loss=[](int x,int y){return max({0,x-y,y-x-1});};
       for(auto [x,y,w]:energy.link)for(int b=0;b<B;b++){
          delta[x*B+b]+=w/S*loss(b,best[y]);
          delta[y*B+b]+=w/S*loss(best[x],b);
       }
       vector<double> shift(n);
       for(int x=0;x<n;x++){
          double total=0;
          for(int t=n-1;t>=0;t--){
              double p=probability[t*n+x]*exp(-delta[x*B+t*B/n]);
              total+=p;shift[x]+=t*p;probability[t*n+x]=total;
          }
          if(total<1.e-40){shift[x]=feeRank[x];continue;}
          shift[x]/=total;
          for(int t=0;t<n;t++)late[t][x]=.65*tau*log(clamp(probability[t*n+x]/total,1.e-7,1.));
       }
       vector<int> seq(n);iota(seq.begin(),seq.end(),0);
       auto token=[&](int x){return a[x].tok;};
       auto value=[&](int y,int x,long long z){
          auto e=y==n?Link{}:edge(y,x);
          return e.gain-D*(rho*e.risk+z*a[x].fee*invB);
       };
       for(int mode=0;mode<2;mode++){
          if(sec()+.06>=stop)break;
          sort(seq.begin(),seq.end(),[&](int x,int y){
             if(!mode&&best[x]!=best[y])return best[x]<best[y];
             return shift[x]<shift[y];
          });
          auto out=linecut::rearrange<8>(seq,token,value).second;offer(out);
#ifdef TRACE
          cerr<<setprecision(13)<<"linecut mode="<<mode<<" steps="<<steps<<" delta="<<gap<<" links="<<energy.link.size()<<" score="<<pts(bestSol)<<" elapsed="<<sec()<<"\n";
#endif
       }
    }
