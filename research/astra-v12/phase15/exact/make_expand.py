from pathlib import Path
p=Path(__file__).parent
s=(p/'interval.cpp').read_text()
s=s.replace('int id[Max],cand[Max]; Mask pred[Max];','''int id[Max],cand[Max]; Mask pred[Max];
struct Piece {
    int a,b,length,l,h,dt;
    L phi,o,f;
    Mask tasks,before;
} item[Max];
int keep,policy;
''')
s=s.replace('    int i=id[u];\n    return c.A[i]+2LL*c.P[i]*x+c.Z0(x,ceil)-c.Z0(x+d[i],!ceil);','''    auto &h=item[u];return h.phi+2*h.f*x+c.Z0(x,ceil)-c.Z0(x+h.dt,!ceil);''')
s=s.replace('void dfs(int depth,int last,int x,L room,L minbill)','void dfs(int depth,int rank,int last,int x,L room,L minbill)')
s=s.replace('nx=x+(last==k?0:d[id[last]])','nx=x+(last==k?0:item[last].dt)')
s=s.replace('for(int i=0;i<k;i++)z[loc+i]=id[cand[i]];', '''int at=loc; for(int i=0;i<k;i++){auto &a=item[cand[i]];for(int j=a.a;j<a.b;j++)z[at++]=cur[j];}''')
s=s.replace('Hi[id[u]]<=loc+depth','item[u].h<=rank').replace('Hi[id[u]]<loc+depth','item[u].h<rank').replace('Lo[id[j]]>loc+depth','item[j].l>rank')
s=s.replace('dfs(depth+1,j,nx,room-z.drop,bill);','dfs(depth+1,rank+item[j].length,j,nx,room-z.drop,bill);')
a=s.index('void solve(int l,int r)'); b=s.index('void setup()')
s=s[:a]+'''L threshold(int i,int j,int x,int end){
    auto &u=item[i],&v=item[j];
    if(flat)return 0;
    if(i==k)return c.charge(phi(j,x,0));
    if(j==k)return c.charge(phi(i,end-u.dt,0));
    Edge e{};e.d=u.dt+v.dt;e.b=2*(u.f+v.f);e.a=u.phi+v.phi+2LL*u.dt*v.f;
    int l=x,r=end-e.d;
    while(l<r){int m=(l+r)/2;if(e.positive(m))r=m;else l=m+1;}
    return c.charge(e.val(l));
}
vector<int> gather(int l,int r){
    vector<int> cuts;
    if(keep>=r-l){for(int x=l;x<=r;x++)cuts.push_back(x);return cuts;}
    vector<pair<L,int>> opts;
    int m=r-l;
    Match ap(m+1);
    for(int i=0;i<=m;i++)for(int j=0;j<=m;j++){
        int a=i==m?(l?cur[l-1]:n):cur[l+i], b=j==m?(r<n?cur[r]:n):cur[l+j];
        if(i==j)continue;
        if(i<m&&j<m){
            if(preds[a][b]||(succs[a]&preds[b]).any()||max(Lo[a]+1,Lo[b])>min(Hi[a]+1,Hi[b]))continue;
        }else if(i==m){
            if(Lo[b]>l||Hi[b]<l)continue;
        }else if(Lo[a]>=r||Hi[a]<r-1)continue;
        L g=upward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk;
        if(!flat){
            Edge e{};e.i=i==m?n:a;e.j=j==m?n:b;e.lo=i==m?tc[l]:j==m?tc[r]-d[a]:tc[l];e.hi=i==m?tc[l]:j==m?tc[r]-d[a]:tc[r]-d[a]-d[b];e.price();
            g-=c.charge(e.val(e.m));
        }
        ap.w[i][j]=g;
    }
    ap.solve();
    for(int i=1;i<m;i++){
        int a=cur[l+i-1],b=cur[l+i];
        L real=upward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk;
        if(!flat){
            Edge e{};e.i=a;e.j=b;e.lo=e.hi=tc[l+i-1];e.price();real=e.top;
        }
        L val=real+ap.u[i-1]+ap.v[i];
        L out=inf,in=inf;
        for(int z=0;z<=m;z++){
            if(z!=i&&ap.w[i-1][z]!=-inf)out=min(out,-ap.w[i-1][z]-ap.u[i-1]-ap.v[z]);
            if(z!=i-1&&ap.w[z][i]!=-inf)in=min(in,-ap.w[z][i]-ap.u[z]-ap.v[i]);
        }
        if(policy==0)val+=max(out,in);
        if(policy==1)val+=out+in;
        if(policy==2)val=real;
        opts.push_back({val,l+i});
    }
    sort(opts.begin(),opts.end());
    cuts={l,r};for(int z=0;z<keep-1;z++)cuts.push_back(opts[z].second);
    sort(cuts.begin(),cuts.end());return cuts;
}
void solve(int l,int r){
    auto cuts=gather(l,r);
    k=cuts.size()-1;loc=l;N=k+1;roots++;
    int Lout=l?cur[l-1]:n,Rout=r<n?cur[r]:n;
    L minbill=seed.bill;int x=tc[l],end=tc[r];
    active.reset();
    item[k]={};
    for(int i=0;i<k;i++){
        pred[i].reset();active.set(i);
        auto &h=item[i];h={};h.a=cuts[i];h.b=cuts[i+1];h.length=h.b-h.a;h.l=l;h.h=r-h.length;
        for(int j=h.a;j<h.b;j++){
            int a=cur[j];
            h.l=max(h.l,Lo[a]-(j-h.a));h.h=min(h.h,Hi[a]-(j-h.a));
            h.phi+=c.A[a]+2LL*c.P[a]*h.dt;
            h.o+=job[a].tok;h.f+=job[a].fee;h.dt+=d[a];
            h.tasks.set(a);h.before|=preds[a];
        }
    }
    Match ap(N);inc=0;
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)if(i!=j&&(item[i].before&item[j].tasks).any())pred[i].set(j);
    for(int i=k-1;i>=0;i--){
        for(int j=0;j<i;j++)if(pred[i][j])item[j].h=min(item[j].h,item[i].h-item[j].length);
    }
    for(int i=0;i<k;i++)
        for(int j=0;j<i;j++)if(pred[i][j])item[i].l=max(item[i].l,item[j].l+item[j].length);
    for(int i=0;i<=k;i++)for(int j=0;j<=k;j++){
        auto &u=item[i],&v=item[j];
        int a=i==k?Lout:cur[u.b-1],b=j==k?Rout:cur[v.a];W[i][j]=Wcol[j][i]=-inf;
        if(i==j)continue;
        if(i<k&&j<k){
            L delta=u.o*v.f-v.o*u.f;
            MinReg[i][j]=max<L>(0,delta);if(i<j)minbill-=MinReg[i][j];
            if(pred[i][j]||max(u.l+u.length,v.l)>min(u.h+u.length,v.h))continue;
        }else if(i==k){if(v.l>l)continue;}
        else if(u.h+u.length<r)continue;
        L g=G[i][j]=upward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk;
        ap.w[i][j]=Wcol[j][i]=W[i][j]=g-threshold(i,j,x,end);
    }
    for(int q=0;q<=k;q++){
        int i=q?q-1:k,j=q<k?q:k;
        int a=i==k?Lout:cur[item[i].b-1],b=j==k?Rout:cur[item[j].a];
        int xx=tc[cuts[q]],yy=i==k?xx:xx-item[i].dt;
        L cst=phi(i,yy,1)+phi(j,xx,1);
        inc+=downward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk-upward(Z(T/M)*mu*cst,4*capB);
    }
    inc-=upward(Z(T/M)*(mu-M)*(capB-seed.bill),capB);
    ap.solve();L margin=ap.score-inc;if(margin<0)throw runtime_error("bad root");
    if(!margin){skips++;return;}
    for(int i=0;i<=k;i++){
        states[0].alive[i]=i;states[0].mt[i]=ap.mate[i];states[0].u[i]=ap.u[i];states[0].v[i]=ap.v[i];
    }
    used=0;stopped=false;long long leaves0=leaves;
    dfs(0,l,k,x,margin,minbill);
    boxes+=used;
    if(!stopped)complete++;
    if(leaves>leaves0+1)positive++;
}
'''+s[b:]
s=s.replace('int only=argc>6?stoi(argv[6]):-1;', '''int only=argc>6?stoi(argv[6]):-1;
    keep=argc>7?stoi(argv[7]):58;policy=argc>8?stoi(argv[8]):0;
    if(keep<2)return 2;''')
s=s.replace('int stride=max(1,len/4);','int stride=max(1,len/6);')
(p/'expand.cpp').write_text(s)
