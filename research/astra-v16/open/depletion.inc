// Factor the independent endpoint loss by chain, then compile it into
// existing tolls. No per-state additional storage or generated-move loops.
struct Depletion {
    float loss[N][N]{};
    void compile(const Potential& d,Schedule& f){
        constexpr double eps=.01;
        for(int x=0;x<n;x++){
            double row=eps,col=eps;
            for(int y=0;y<n;y++){
                row+=d.projected[x][y];
                col+=d.projected[y][x];
            }
            for(int b=0;b<d.m;b++){
                double r=row,c=col;
                for(int k=0;k<d.l[b];k++){
                    int y=d.at[b][k];
                    double v=r-d.projected[x][y],w=c-d.projected[y][x];
                    loss[x][y]=.5*d.opt.edgeT*log((v*w)/(r*c));r=v;c=w;
                }
            }
        }
        for(int x=0;x<n;x++){
            for(int b=0;b<d.m;b++){
                if(b==d.axis[x]){
                    for(int k=0;k<d.rank[x];k++)f.base[x]+=loss[x][d.at[b][k]];
                    for(int k=d.rank[x]+1;k<d.l[b];k++)f.base[x]-=loss[d.at[b][k]][x];
                    continue;
                }
                float debit=0,terminal=0;
                for(int k=d.l[b]-1;k>=0;k--){
                    int y=d.at[b][k];
                    terminal+=loss[x][y];
                    debit-=loss[x][y]+loss[y][x];
                    f.debit[x][y]+=debit;
                }
                f.base[x]+=terminal;
            }
        }
    }
};
