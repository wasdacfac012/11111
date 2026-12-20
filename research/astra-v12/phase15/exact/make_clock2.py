from pathlib import Path
p=Path(__file__).parent
s=(p/'clock_v0.cpp').read_text()
s=s.replace('int off[Max]; bool dd[Max][Max];','''int off[Max]; bool dd[Max][Max];
struct Pref{int i,j,k;};
vector<Pref> preprice;
int dbase; 
vector<double> taupref,gpref;''')
s=s.replace('int i,j,l,r,at;L w,val;', 'int i,j,l,r,at;L w,val;routing::Edge ce;')
s=s.replace('int x,y,j; float a,b;double base;', 'int x,y,w,j; float a,b;double base;')
a=s.index('    dim=off');b=s.index('    sort(order,order+n,[](int i,int j){return d[i]<d[j];});')
s=s[:a]+'''    dbase=off[n]+(K+1)+n+1;dim=dbase;
    if(!flat){
        for(int i=0;i<n;i++)job[i].tok=d[i];
        c.build(0,0,mu,H,K);
        for(int i=0;i<n;i++)job[i].tok-=4*job[i].fee;
        constant=(mu-M)*(T/M)-charge(c.C-2*(ff*ff-fsq));
    }
'''+s[b:]
s=s.replace('    rows.resize(n+1);','''    for(int i=0;i<n;i++)for(int j:post[i])if(high[i]+d[i]>low[j]){
        preprice.push_back({i,j,dim});dim+=K;
    }
    init.resize(dim);prices.resize(dim);
    for(int q=dbase;q<dim;q++)prices[q]=.085;
    taupref.resize(2*off[n]+2*(K+1));gpref.resize(taupref.size());
    rows.resize(n+1);''')
s=s.replace('arcs.push_back({i,j,l,r,l,G[i][j],0});','''arcs.push_back({i,j,l,r,l,G[i][j],0,{}});
        auto &a=arcs.back().ce;
        a.i=i;a.j=j;a.lo=l;a.hi=r;if(!flat)a.price();''')
a=s.index('void weights(');b=s.index('double interp(')
s=s[:a]+'''int O(int i,int k){return off[n]+K+1+off[i]+k;}
void preference(const VD &p){
    fill(taupref.begin(),taupref.end(),0.);
    for(auto e:preprice){
        double v=0;
        for(int k=1;k<=K;k++){
            double u=p[e.k+k-1];v+=u*u;
            taupref[off[e.j]+k]+=v;
            taupref[O(e.i,k)]-=v;
        }
    }
}
L safecharge(const E &e,int x){return flat?0:c.charge(e.ce.val(x));}
void weights(const vector<double>&p, Match& m){
    preference(p);
    vector<L>a(dbase),b(taupref.size());
    auto convert=[](double v){
        if(!(fabs(v)<=1e5))throw runtime_error("dual overflow");
        return llround(v*Scale);
    };
    for(int x=0;x<dbase;x++)a[x]=convert(p[x]);
    // Each precedence multiplier curve is rounded before summing.
    for(auto e:preprice){
        double v=0;
        for(int k=1;k<=K;k++){
            double u=p[e.k+k-1];v+=u*u;L y=convert(v);
            b[off[e.j]+k]+=y;b[O(e.i,k)]-=y;
        }
    }
    for(int i=0;i<=n;i++)for(int k=0;k<=K;k++)
        if(abs(b[off[i]+k])>1000000000000LL || abs(b[O(i,k)])>1000000000000LL)
            throw runtime_error("precedence range");
    for(auto &e:arcs){
        int i=e.i,j=e.j;
        e.val=-inf;
        auto add=[&](int x){
            int y=x+d[i],k=min(K-1,y/step),t=y-k*step,v=O(i,k);
            return at(a,i,x)-at(a,j,y)+at(b,j,y)+b[v]*(step-t)+b[v+1]*t;
        };
        auto exact=[&](int x){
            L v=e.w+upward(add(x),step)-safecharge(e,x);
            if(v>e.val)e.val=v,e.at=x;
        };
        if(flat){sample(e,exact);}
        else{
            exact(e.ce.m);
            auto solve=[&](int l,int r){
                int k=min(K-1,l/step),h=min(K-1,(l+d[i])/step);
                int u=off[i]+k,v=off[j]+h,z=O(i,h);
                L slope=a[u+1]-a[u]-a[v+1]+a[v]+b[v+1]-b[v]+b[z+1]-b[z];
                L best=e.w+upward(add(slope>=0?r:l),step)-safecharge(e,clamp(e.ce.m,l,r));
                if(best<=e.val)return;
                if(!slope){exact(clamp(e.ce.m,l,r));return;}
                // Find argmax over integer starts in this interval. Integer
                // fixed-point arithmetic. Compare positive forward differences.
                Z S=Z(slope)*4*capB;
                Z F=Z(T/M)*mu*step;
                while(l<r){
                    int t=(l+r)/2;L x,y;L f=c.dZ(t,x),g=c.dZ(t+e.ce.d,y);
                    Z val=(Z(e.ce.b)*x+f)*y-Z(g)*x;
                    if(val*F>=S*x*y)r=t;else l=t+1;
                }
                exact(l);
            };
            int l=e.l;
            while(l<=e.r){
               int r=min(e.r,min((l/step+1)*step-1,((l+d[i])/step+1)*step-d[i]-1));
               solve(l,r);l=r+1;
            }
        }
        m.w[i][j]=e.val;
    }
    m.solve();
}
''' + s[b:]
# numerical range of S*x*y: |slope|<=8e12, capB<=1e15, x,y<=90000 ->2.6e38; guard
s=s.replace('Z S=Z(slope)*4*capB;', 'if(abs(slope)>4000000000000LL)throw runtime_error("slope"); Z S=Z(slope)*4*capB;')
# Important: exact(l) rounds local max outward, approximation at other 
# starts may exceed its value. Not a proof issue: exact unrounded max dominates.
s=s.replace('    sample(e,[&](int x){', '    auto run=[&](int x){')
s=s.replace('double z=(i==n?0:interp(init,i,x))-(j==n?0:interp(init,j,y))+(e.w-charge(fee[i]*x))/Scale;', 'double z=(e.w-safecharge(e,x))/Scale;')
s=s.replace('bag[i].push_back({u,v,colidx(j),float(a),float(b),z});\n    });','bag[i].push_back({u,v,O(i,v-off[j]),colidx(j),float(a),float(b),z});\n    };sample(e,run);if(!flat&&e.at!=e.l&&e.at!=e.r)run(e.at);')
s=s.replace('g.assign(dim,0);double z=0;','preference(p);fill(gpref.begin(),gpref.end(),0.);g.assign(dim,0);double z=0;')
s=s.replace('tmp[t++]=h;maxy=max(maxy,h);', 'h+=(1-a.b)*(taupref[a.y]+taupref[a.w])+a.b*(taupref[a.y+1]+taupref[a.w+1]);tmp[t++]=h;maxy=max(maxy,h);')
s=s.replace('g[a.y]-=(1-a.b)*h;g[a.y+1]-=a.b*h;', 'g[a.y]-=(1-a.b)*h;g[a.y+1]-=a.b*h;gpref[a.y]+=(1-a.b)*h;gpref[a.w]+=(1-a.b)*h;gpref[a.y+1]+=a.b*h;gpref[a.w+1]+=a.b*h;')
s=s.replace('    return z;\n}\nint train', '''    for(auto e:preprice){
        double h=0;
        for(int k=K;k>=1;k--){
            h+=gpref[off[e.j]+k]-gpref[O(e.i,k)];g[e.k+k-1]=2*p[e.k+k-1]*h;
        }
    }
    return z;
}
int train''')
(p/'clock.cpp').write_text(s)
