from pathlib import Path
p=Path(__file__).parent
s=(p/'clock_v2.cpp').read_text()
s=s.replace('    for(auto &e:arcs){\n        int i=e.i,j=e.j;\n        e.val=-inf;', '''    // Guard all int64 interpolation arithmetic, including very coarse meshes.
    for(L z:a)if(abs(z)>(1LL<<60)/step)throw runtime_error("clock range");
    for(L z:b)if(abs(z)>(1LL<<60)/step)throw runtime_error("precedence clock range");
    L left[Max],right[Max];
    bool prior=!m.u.empty();
    if(prior&&!flat){
        for(int i=0;i<n;i++){
            left[i]=right[i]=-inf;
            for(int l=low[i];l<=high[i];){
                int r=min(high[i],min((l/step+1)*step-1,((l+d[i])/step+1)*step-d[i]-1));
                int x=clamp(c.anchor[i],l,r);
                L v=c.charge(c.A[i]+2LL*c.P[i]*x+c.Z0(x,0)-c.Z0(x+d[i],1));
                for(int a0:{l,r}){
                    int y=a0+d[i],k=min(K-1,y/step),t=y-k*step,z=O(i,k);
                    left[i]=max(left[i],upward(at(a,i,a0)+b[z]*(step-t)+b[z+1]*t,step)-v);
                    right[i]=max(right[i],upward(at(b,i,a0)-at(a,i,a0),step)-v);
                }
                l=r+1;
            }
        }
    }
    for(auto &e:arcs){
        int i=e.i,j=e.j;
        e.val=-inf;
        if(!prior&&!flat&&preprice.empty()){
            m.w[i][j]=e.val=e.ce.top;e.at=e.ce.m;continue;
        }
        if(prior&&!flat&&i<n&&j<n){
            L v=e.w+left[i]+right[j];
            if(v+m.u[i]+m.v[j]<-Scale*.04){
                m.w[i][j]=e.val=v;e.at=e.ce.m;
                continue;
            }
        }''')
s=s.replace('if(abs(slope)>4000000000000LL)','if(abs(slope)>4000000000000LL)')
s=s.replace('    if(e.active)return;e.active=true;', '    e.active=true;')
s=s.replace('    auto run=[&](int x){','''    int L=bag[i].size();
    double best=-1e300;
    const VD &p=prices;
    auto run=[&](int x){''')
s=s.replace('        bag[i].push_back({u,v,O(i,v-off[j]),colidx(j),float(a),float(b),z});','''        int n1=O(i,v-off[j]);
        double t=z+p[u]+a*(p[u+1]-p[u])-p[v]-b*(p[v+1]-p[v]);
        t+=(1-b)*(taupref[v]+taupref[n1])+b*(taupref[v+1]+taupref[n1+1]);
        if(t<best-.035)return;
        best=max(best,t);
        bag[i].push_back({u,v,n1,colidx(j),float(a),float(b),z});''')
s=s.replace('    };sample(e,run);if(!flat&&e.at!=e.l&&e.at!=e.r)run(e.at);','''    };
    if(!flat)run(e.at);
    sample(e,run);
    int used=L;
    for(int u=L;u<(int)bag[i].size();u++){
        auto &a=bag[i][u];double h=a.base+p[a.x]+a.a*(p[a.x+1]-p[a.x])-p[a.y]-a.b*(p[a.y+1]-p[a.y]);
        h+=(1-a.b)*(taupref[a.y]+taupref[a.w])+a.b*(taupref[a.y+1]+taupref[a.w+1]);
        if(h>=best-.035)bag[i][used++]=a;
    }
    bag[i].resize(used);''')
s=s.replace('    auto process=[&](const vector<int>&r,int k){','''    for(auto&v:bag)v.clear();
    auto process=[&](const vector<int>&r,int k){''')
s=s.replace('activate(arcs[a[i]]);','arcs[a[i]].active=true;')
s=s.replace('        prices[colidx(i)]=m.v[i]/Scale;\n    }','''        prices[colidx(i)]=m.v[i]/Scale;
    }
    for(auto&e:arcs)if(e.active)activate(e);''')
s=s.replace('if(t<best-.035)','if(t<best-.185)').replace('if(h>=best-.035)','if(h>=best-.185)')
s=s.replace('for(double t:{.025,.006,.0015,.0003})','for(double t:{.012,.003,.00075,.0002})')
(p/'clock.cpp').write_text(s)
