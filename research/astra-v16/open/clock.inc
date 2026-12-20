    // Non-backtracking, variable-duration walk. All arc values and ratios are instance-derived.
    int span[M],offset[M+1],Tclock,Eclock,maxSpan;
    struct Choice {int j,back;double w;};
    vector<Choice> arcs;
    vector<double> suffix,baseclock,occclock,tape,arrivals,dualclock;
    vector<float> yclock;
    float shadow[M][M];
    bool initClock(int degree){
        Tclock=2*n;
        int ttl=0;
        for(int i=0;i<n;i++){span[i]=max(1,int(2*mass[i]));ttl+=span[i];}
        while(ttl!=Tclock){
          int x=-1;double score=-1.e30;int sign=ttl<Tclock?1:-1;
          for(int i=0;i<n;i++)if(span[i]+sign>=1){
            double merit=sign*(2*mass[i]-span[i]);
            if(merit>score)score=merit,x=i;
          }
          if(x<0)return false;
          span[x]+=sign;ttl+=sign;
        }
        maxSpan=*max_element(span,span+n);if(maxSpan>80)return false;
        bitset<M> selected[M];
        for(int t=0;t<2;t++)for(int i=0;i<n;i++){
           int k=min(n-1,t?3:degree);
           int order[M];iota(order,order+n,0);
           auto rank=[&](int j){return j==i?-1.:t?overlap[j][i]:overlap[i][j];};
           nth_element(order,order+k,order+n,[&](int a,int b){return rank(a)>rank(b);});
           for(int l=0;l<k;l++){int j=order[l];selected[t?j:i][t?i:j]=true;}
        }
        double center=0;
        for(int i=0;i<n;i++){
           double z=0;
           for(int j=0;j<n;j++)if(selected[i][j])z+=arcK[i][j]*exp((price[i]+price[j])*.5/tau);
           center+=log(max(1.e-100,z))/n;
        }
        arcs.clear();
        vector<int> revIndex(n*n,-1);
        for(int i=0;i<n;i++){
           offset[i]=arcs.size();
           for(int j=0;j<n;j++)if(selected[i][j]){
             int k=revIndex[i*n+j]=arcs.size();
             int q=revIndex[j*n+i];if(q>=0)arcs[q].back=k;
             arcs.push_back({j,q,arcK[i][j]*exp(-center)});
           }
        }
        Eclock=offset[n]=arcs.size();
        int K=Tclock*n;
        yclock.resize(K);occclock.resize(K);baseclock.resize(Tclock+1);suffix.resize(K);
        tape.resize(size_t(Eclock)*Tclock);
        arrivals.resize(size_t(Eclock)*(maxSpan+1));
        dualclock.resize(n);
        for(int t=0;t<Tclock;t++)for(int i=0;i<n;i++)
            yclock[t*n+i]=float(-eta*(charge(i,.5f*t)-minPen[i])/tau);
        return true;
    }
    double clockPass(bool finish){
       constexpr double neg=-1.e80;
       for(int i=0;i<n;i++)dualclock[i]=price[i]/tau;
       double ext[M];baseclock[Tclock]=0;
       for(int t=Tclock-1;t>=0;t--){
         if(!(t&31)&&sec()>cutoff)return neg;
         double high=neg;
         auto now=suffix.data()+t*n;
         auto step=tape.data()+t*Eclock;
         for(int i=0;i<n;i++){
           int u=t+span[i];
           now[i]=neg;
           if(u>Tclock||yclock[t*n+i]<-40||baseclock[u]==neg)continue;
           double tot=1.;
           if(u<Tclock){
             auto next=suffix.data()+u*n;auto after=tape.data()+u*Eclock;
             tot=0;
             for(int a=offset[i];a<offset[i+1];a++){
               auto e=arcs[a];
               double w=e.w*next[e.j];
               if(w&&e.back>=0)w*=max(0.,1-after[e.back]);
               step[a]=w;tot+=w;
             }
             if(tot<1.e-160)continue;
             double inv=1./tot;for(int a=offset[i];a<offset[i+1];a++)step[a]*=inv;
           }else fill(step+offset[i],step+offset[i+1],0.);
           ext[i]=baseclock[u]+log(tot);
           now[i]=ext[i]+dualclock[i]+yclock[t*n+i];high=max(high,now[i]);
         }
         baseclock[t]=high;
         for(int i=0;i<n;i++){
            if(finish&&!(t&1))u[t/2][i]=float(price[i]+eta*minPen[i]+tau*(now[i]==neg?-60.:clamp(ext[i]-high,-90.,90.)));
            now[i]=now[i]==neg||now[i]<high-50?0.:exp(now[i]-high);
         }
       }
       double z=accumulate(suffix.begin(),suffix.begin()+n,0.);
       if(z<=0)return neg;
       fill_n(occ,n,0.);fill(occclock.begin(),occclock.end(),0.);fill(arrivals.begin(),arrivals.end(),0.);
       for(int i=0;i<n;i++)occclock[i]=suffix[i]/z;
       if(finish){
          for(int i=0;i<=n;i++)fill_n(shadow[i],n+1,0.f);
          for(int i=0;i<n;i++)shadow[n][i]=occclock[i];
       }
       for(int t=0;t<Tclock;t++){
         if(!(t&31)&&sec()>cutoff)return neg;
         auto step=tape.data()+t*Eclock;
         auto incoming=arrivals.data()+(t%(maxSpan+1))*Eclock;
         for(int i=0;i<n;i++){
           double qi=occclock[t*n+i];
           if(qi<1.e-14)continue;
           occ[i]+=qi;int next=t+span[i];
           if(next==Tclock){if(finish)shadow[i][n]+=qi;continue;}
           double scale=qi;
           for(int a=offset[i];a<offset[i+1];a++){
             if(incoming[a])scale+=incoming[a]*step[a]/max(1.e-14,1-step[a]);
           }
           auto landed=occclock.data()+next*n;
           auto received=arrivals.data()+(next%(maxSpan+1))*Eclock;
           for(int a=offset[i];a<offset[i+1];a++){
             auto e=arcs[a];
             double q=step[a]*max(0.,scale-incoming[a]/max(1.e-14,1-step[a]));
             landed[e.j]+=q;if(e.back>=0)received[e.back]+=q;
             if(finish)shadow[i][e.j]+=q;
           }
         }
         fill_n(incoming,Eclock,0.);
       }
       return baseclock[0]+log(z)-accumulate(dualclock.begin(),dualclock.end(),0.);
    }
    bool trainClock(double beta,double temp,double pressure,int count,double stop){
       if(n<3)return false;
       eta=beta;tau=tauBase*temp;cutoff=stop;matrix();
       for(int i=0;i<n;i++){
         double z=0;for(int t=0;t<n;t++)z+=expt[t][i];
         price[i]=-tau*log(max(1.e-12,z));
       }
       pairPrior();if(!initClock(16))return false;
       double best=1.e100,bp[M],vel[M]={},step=.48;
       for(int k=0;k<count;k++){
          double v=clockPass(false);if(v<-1.e70||sec()>stop)return false;
          if(v<best){best=v;copy_n(price,n,bp);}
          else if(v>best+n*.05){step*=.65;copy_n(bp,n,price);fill_n(vel,n,0.);continue;}
          for(int i=0;i<n;i++){
             double q=clamp(log(max(1.e-15,occ[i])),-4.,4.);
             vel[i]=.38*vel[i]+q;
             price[i]=clamp(price[i]-step*tau*vel[i],-95*tau,95*tau);
          }
       }
       copy_n(bp,n,price);if(clockPass(true)<-1.e70)return false;
       fit=0.;expBill=0;
       for(int i=0;i<n;i++){
          fit+=abs(occ[i]-1.)/n;double tail=0;
          for(int t=Tclock-1;t>=0;t--){
             tail+=occclock[t*n+i];
             expBill+=occclock[t*n+i]*charge(i,.5f*t);
             if(!(t&1))late[t/2][i]=float(pressure*tau*log(clamp(tail/max(1.e-20,occ[i]),1.e-7,1.)));
          }
       }
       return true;
    }
    void predictive(int t){
       for(int i=0;i<n;i++){
          auto&c=cond[i];int list[4]={};double val[4]={};int z=2*t;
          if(z+span[i]<Tclock&&suffix[z*n+i]>0){
             for(int a=offset[i];a<offset[i+1];a++){
               double p=tape[z*Eclock+a];if(p<=val[3])continue;
               int k=3;while(k&&p>val[k-1])val[k]=val[k-1],list[k]=list[k-1],--k;
               val[k]=p;list[k]=due[arcs[a].j];
             }
          }
          double used[16]={};
          for(int k=0;k<4;k++)c.id[k]=list[k];
          c.loss[0]=0;
          for(int k=1;k<16;k++){
            used[k]=used[k&(k-1)]+val[__builtin_ctz(k)];
            c.loss[k]=float(prediction*tau*remaining(used[k]/1.04));
          }
       }
    }
