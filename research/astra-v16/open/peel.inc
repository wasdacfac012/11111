    // Bidirectional elimination. Both endpoints share ONE residual matching.
    bool peel(int width,int k,double stop){
        stage=0;
        for(int i=0;i<n;i++)due[bydue[i]]=i;
        beam=min(WMAX,width);kth=k;prepareFlow();
        struct Right {int node;float at;};
        vector<Right> rb{{n,float(n)}},rb2;
        int L=0,R=n-1,pos[M];
        double prob[M]{};
        float reverseMsg[M]={},leftMsg[M]={};
        Route root{};root.trace=-1;root.last=n;for(int i=0;i<n;i++){root.rem.set(i);prob[i]=occ[i];}
        a0.clear();a0.push_back(root);a0.reserve(beam+2);a1.reserve(beam+2);
        bk.clear();bk.reserve(n*beam+1);pc.reserve(beam*kth+32);chosen.reserve(3*beam+4);
        // Repeatedly resolve one outside slot. A band schedule keeps labels comparable.
        for(int t=0;t<n;t++){
            if(sec()>stop)return false;
            bool back=t>=n/2;
            int rank=pos[t]=back?R--:L++; ++serial;++tuid;
            double z=0;
            for(int j=0;j<n;j++)z+=fo[rank][j]*ba[rank][j];
            for(int j=0;j<n;j++){
                prob[j]-=fo[rank][j]*ba[rank][j]/z;
                future[j]=float(.65*tau*log(clamp(prob[j]/max(1.e-20,occ[j]),1.e-7,1.)));
                if(back)reverseMsg[j]=float(tau*log(max(1.e-80,fo[rank][j]/max(1.e-120,expt[rank][j]*zPrice[j]))));
                else leftMsg[j]=float(tau*log(max(ba[rank][j],1.e-80)));
                target[j]=price[j]+eta*(minPen[j]-pen[rank][j])+(back?reverseMsg[j]:leftMsg[j])-future[j];
            }
            for(int x=0;x<(n+7)/8;x++){
                auto f=penalty[x];f[0]=0;
                for(int j=1;j<256;j++){
                    int i=8*x+__builtin_ctz(j);
                    f[j]=f[j&(j-1)]+(i<n?future[bydue[i]]:0);
                }
            }
            pc.clear();
            for(int p=0;p<int(a0.size());p++){
                auto& x=a0[p];int a=x.last,b=rb[p].node,h=back?b:a;
                auto&d=row[h];
                auto grade=[&](int j){return target[j]+(h==n?0.f:back?arcValue[j][h]:arcValue[h][j]);};
                if(d.tag!=serial){
                   d.tag=serial;
                   for(int j=0;j<n;j++)d.opt[j]={j,grade(j)};
                   d.sz=min(kth,n);if(d.sz<n)nth_element(d.opt,d.opt+d.sz,d.opt+n);
                }
                auto& flow=r0[p];
                float raw=x.score+pressure(x.rem)+(back?leftMsg[a]:reverseMsg[b]);
                int prior=pc.size();
                auto add=[&](int j){
                   if(!x.rem.has(due[j]))return;
                   int i1=back?j:a,i2=back?b:j;
                   float cond=flow.value-remaining(1-flow.out[i1]/startFlow.out[i1])-remaining(1-flow.in[i2]/startFlow.in[i2]);
                   for(auto y:outflow[i1])if(y.x!=i2&&(y.x==b||(y.x!=n&&x.rem.has(due[y.x]))))cond+=remaining(y.w/flow.in[y.x]);
                   for(auto y:inflow[i2])if(y.x!=i1&&(y.x==a||(y.x!=n&&x.rem.has(due[y.x]))))cond+=remaining(y.w/flow.out[y.x]);
                   float s=max(0.f,min(float(n),back?rb[p].at-float(mass[j]):x.s));
                   float g=grade(j)+eta*(pen[rank][j]-charge(j,s));
                   float f=raw+g+tau*influence*cond;
                   U hash=x.hash^(salt[j]*0xD1342543DE82EF95ULL);
                   hash^=back?(a==n?0:salt[a]*77):(b==n?0:salt[b]*77);
                   unsigned slot=hash>>48;
                   while(label[slot]==tuid&&key[slot]!=hash)slot=(slot+1)&(HSIZE-1);
                   if(label[slot]!=tuid){
                     label[slot]=tuid;key[slot]=hash;index[slot]=pc.size();
                     pc.push_back({p,j,f,cond,g});
                   }else if(pc[index[slot]].rank<f)pc[index[slot]]={p,j,f,cond,g};
                };
                int visible=0;for(int r=0;r<d.sz;r++)if(x.rem.has(due[d.opt[r].j])){add(d.opt[r].j);visible++;}
                if(!visible||n-t<=8){
                   for(int r=0;r<(n+63)/64;r++){
                     U m=x.rem.x[r];while(m)add(bydue[r*64+pop(m)]);
                   }
                }
            }
            if(pc.empty())return false;
            if(int(pc.size())>beam){nth_element(pc.begin(),pc.begin()+beam,pc.end());pc.resize(beam);}
            a1.clear();r1.clear();rb2.clear();
            for(auto c:pc){
                auto y=a0[c.parent];auto e=rb[c.parent];int j=c.j;
                copyFlow(c.parent,back?j:y.last,back?e.node:j,c.cond);
                y.rem.reset(due[j]);y.hash^=salt[j];
                y.score+=c.raw-(back?reverseMsg[j]:leftMsg[j])+future[j];
                if(back){e.node=j;e.at-=mass[j];}
                else {y.last=j;y.s+=mass[j];}
                bk.push_back({y.trace,j});y.trace=int(bk.size())-1;
                a1.push_back(y);rb2.push_back(e);
            }
            a0.swap(a1);r0.swap(r1);rb.swap(rb2);stage=t+1;
        }
        // Transform the growth order back to chronological slot order.
        vector<Step> tape;tape.reserve(n*a0.size());
        int seq[M];for(auto&x:a0){
            int at=x.trace;
            for(int i=n-1;i>=0;i--){seq[pos[i]]=bk[at].j;at=bk[at].prev;}
            for(int i=0;i<n;i++){tape.push_back({at,seq[i]});at=int(tape.size())-1;}
            x.trace=at;
        }
        bk.swap(tape);
        return finish();
    }
