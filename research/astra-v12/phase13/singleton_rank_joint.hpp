#pragma once
#include "singleton_rank.hpp"
#include "../phase12/primal_model.hpp"

// Rank-mode coupled assignments; monotonically transfer nonnegative reduced
// slacks between factors instead of fitting smoothed multipliers. Full-window
// singleton only. Every update is an exact integer reparameterization.
namespace astra_rank_diffusion {
using namespace astra_primal;
struct Joint {
    int H=1,bins=0,step=1,G=0,sweeps=0;
    L mu=M,constant=0,rootTop=0,lastTop=0;
    vector<L> modes,pout,pin,startW,endW;
    vector<int> aBin,bBin,rankMode;
    vector<astra_singleton_rank::Group> groups;
    unique_ptr<Match>A,D;
    vector<L> history;
    double generated=0;
    int rb(int t)const{return t/step;}
    int pidx(int i,int b)const{return i*bins+b;}
    size_t idx(int i,int j)const{return (size_t(i)*n+j)*G;}
    bool supported()const{
        if(edges||n<2)return false;
        for(int i=0;i<n;i++)if(Lo[i]!=0||Hi[i]!=n-1)return false;
        return true;
    }
    L benefit(int i,int j)const{return upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;}
    L fee(I64 x)const{return downward(Z(T/M)*mu*x,4*capB);}
    L arcMode(int i,int j,int g)const{
        if(i==n)return startW[j]+pin[pidx(j,0)];
        if(j==n)return endW[i]+pout[pidx(i,rb(n-1))];
        return modes[idx(i,j)+g]+pout[pidx(i,aBin[g])]+pin[pidx(j,bBin[g])];
    }
    L rankWeight(int i,int j,int t)const{
        return arcMode(i,j,i==n||j==n?0:rankMode[t]);
    }
    L slotWeight(int i,int t)const{return -pout[pidx(i,rb(t))]-pin[pidx(i,rb(t))];}
    void solveA(){
        A=make_unique<Match>(n+1);
        for(int i=0;i<n;++i){
            const L *out=pout.data()+i*bins;
            for(int j=0;j<n;++j)if(i!=j){
                const L *in=pin.data()+j*bins,*w=modes.data()+idx(i,j);
                L best=-inf;
                for(int g=0;g<G;++g)best=max(best,w[g]+out[aBin[g]]+in[bBin[g]]);
                A->w[i][j]=best;
            }
            A->w[i][n]=endW[i]+out[rb(n-1)];
            A->w[n][i]=startW[i]+pin[pidx(i,0)];
        }
        A->solve();
    }
    void solveD(){
        D=make_unique<Match>(n);
        for(int i=0;i<n;++i)for(int t=0;t<n;++t)D->w[i][t]=slotWeight(i,t);
        D->solve();
    }
    bool build(const Seq& witness,L multiplier=M,int nb=24){
        if(!supported()||nb<1||nb>64)return false;
        H=max(1,witness.empty()?Q+85000*(n-1):Q+eval(witness).arcs.gain);
        mu=multiplier;step=(n+nb-1)/nb;bins=(n+step-1)/step;
        groups=astra_singleton_rank::rank_bins(n,nb);G=groups.size();
        aBin.resize(G);bBin.resize(G);rankMode.resize(n-1);
        for(int g=0;g<G;++g){
            aBin[g]=rb(groups[g].l);bBin[g]=rb(groups[g].l+1);
            for(int t=groups[g].l;t<=groups[g].h;++t)rankMode[t]=g;
        }
        if(size_t(n)*n*G>14000000)return false;
        vector<astra_singleton_rank::Job> raw(n);
        for(int i=0;i<n;++i)raw[i]={job[i].tok,job[i].fee};
        {
            astra_singleton_rank::Model fast;if(!fast.build(raw,groups))return false;
            constant=(T/M)*(mu-M)-downward(Z(T/M)*mu*(fast.pair_min()+fixedBill),capB);
            modes.assign(size_t(n)*n*G,-inf);startW.resize(n);endW.resize(n);
            for(int i=0;i<n;++i){
                startW[i]=benefit(n,i)-fee(fast.start(i));endW[i]=benefit(i,n)-fee(fast.end(i));
                for(int j=0;j<n;++j)if(i!=j){
                    L gg=benefit(i,j);auto z=idx(i,j);
                    for(int g=0;g<G;++g)modes[z+g]=gg-fee(fast.cost(i,j,g));
                }
            }
        } // release physical fee array before assignment training
        generated=sec();
        pout.assign(n*bins,0);pin.assign(n*bins,0);
        solveA();solveD();rootTop=lastTop=A->score+D->score;history={rootTop};
        return true;
    }
    // Arc factor's reduced slack, exact at mode level. In each task+bin
    // take the minimum feasible incident slack. Adding floor(min/2) to
    // either incident price preserves every arc dual inequality.
    void arcToSlot(){
        vector<L>out(n*bins,inf),in(n*bins,inf);
        for(int i=0;i<n;++i){
            const L*po=pout.data()+i*bins;
            for(int j=0;j<n;++j)if(i!=j){
                const L*pi=pin.data()+j*bins,*w=modes.data()+idx(i,j);
                const L du=-A->u[i]-A->v[j];
                L*oo=out.data()+i*bins,*ii=in.data()+j*bins;
                for(int g=0;g<G;++g){
                    int a=aBin[g],b=bBin[g];L slack=du-w[g]-po[a]-pi[b];
                    assert(slack>=0);
                    oo[a]=min(oo[a],slack);ii[b]=min(ii[b],slack);
                }
            }
            int a=pidx(i,rb(n-1)),b=pidx(i,0);
            out[a]=min(out[a],-A->u[i]-A->v[n]-endW[i]-pout[a]);
            in[b]=min(in[b],-A->u[n]-A->v[i]-startW[i]-pin[b]);
        }
        for(int z=0;z<n*bins;++z){
            assert(out[z]>=0&&out[z]<inf&&in[z]>=0&&in[z]<inf);
            pout[z]+=out[z]/2;pin[z]+=in[z]/2;
        }
        // The A dual is still feasible; every old matched arc has a
        // zero-slack maximizing mode so its weight is unchanged.
    }
    // D matrix columns in a rank bin are identical. Hungarian's exact
    // column potentials therefore agree; assert that fact. Transfer the
    // integer slack into the adjacent arc factors, split without roundoff.
    void slotToArc(int split=1){
        for(int i=0;i<n;++i)for(int b=0;b<bins;++b){
            int t=b*step;
            L slack=-D->w[i][t]-D->u[i]-D->v[t];
            assert(slack>=0);
            for(int h=t+1;h<min(n,t+step);++h)assert(D->v[h]==D->v[t]);
            int z=pidx(i,b);
            L cut=split==0?0:split==2?slack:slack/2;
            pout[z]-=cut;pin[z]-=slack-cut;
        }
        // The D dual is still feasible and now every D entry is tight.
    }
    void iterate(int cap,double end,int split=1){
        while(sweeps<cap&&sec()<end-.18){
            const L oldA=A->score,oldD=D->score;
            arcToSlot();solveD();L newD=D->score;
            if(newD>oldD)throw logic_error("arc-to-slot bound increased");
            slotToArc(split);solveA();
            if(A->score>oldA)throw logic_error("slot-to-arc bound increased");
            lastTop=A->score+newD;++sweeps;history.push_back(lastTop);
            assert(lastTop<=history[history.size()-2]);
            // Recompute mode weights for D in reparameterized matrix so
            // donor/diagnostic slot dual and prices refer to same system.
            // Optimal D score and its matching are unchanged; only w changes.
            for(int i=0;i<n;++i)for(int t=0;t<n;++t){
                D->w[i][t]=slotWeight(i,t);
                assert(D->w[i][t]+D->u[i]+D->v[t]==0);
            }
        }
    }
    double scoreUB(L value)const{return (double)exact::ub(H,value+constant)/T;}
    double gap(const Seq&p)const{return scoreUB(lastTop)-astra_primal::score(eval(p));}
    // A complete path mode surrogate must upper-bound the actual tangent.
    // Exact cancel check and outward-linear threshold used in small exhaustive.
    L routeMode(const Seq&p)const{
        L z=arcMode(n,p.front(),0)+arcMode(p.back(),n,0);
        for(int t=0;t<n;++t){
            z+=slotWeight(p[t],t);
            if(t+1<n)z+=rankWeight(p[t],p[t+1],t);
        }
        return z;
    }
};
}
