// Internal methods of Chart. Replacements [a,b) must leave one unchanged task
// before the next replacement, which makes all cross-boundary deltas additive.
struct Move {
    Label x;
    Link change;
    int a,b,to;
    double value;
};
struct Line {
    double value;
    I64 bill;
    Link delta;
};
struct Path {
    Line data;
    int parent,id;
};
vector<Move> moves;
vector<int> out[Max];
Line suffix[Max];
int choice[Max];
I64 minimum[Max];
int lowerGain[Max],upperGain[Max];
bool collect=false;
long long combinations=0,totalMoves=0,packingGain=0,packedActions=0;
void append(const Label& x,int a,int b,Link border){
    if(moves.size()>=250000||p[a]==x.first||p[b-1]==x.last)return;
    Link change=x.delta+border;
    if(x.bill>=0&&change.gain<=0&&change.risk>=0)return;
    moves.push_back({x,change,a,b,min(n,b+1),change.gain-wRisk*change.risk-q0*x.bill*invB});
}
double logscore(const Line& u){
    return log1p(u.delta.gain/q0)-u.delta.risk/500000.-u.bill*invB;
}
void materialize(Seq ids,const Line& u){
    if(current.bill+u.bill>capB||logscore(u)<=record+1e-14)return;
    record=logscore(u);++packingGain;
    next.clear();int t=0;
    for(int id:ids){
        auto& m=moves[id];
        next.insert(next.end(),p.begin()+t,p.begin()+m.a);
        restoreOne(m.x.left);restoreOne(m.x.right);
        t=m.b;
    }
    next.insert(next.end(),p.begin()+t,p.end());
    packedActions+=ids.size();
}
double lag(double mu,const Line& u){return u.value-mu*u.bill;}
I64 optimize(double mu){
    suffix[n]={};
    for(int i=n-1;i>=0;--i){
        auto& best=suffix[i];
        best=suffix[i+1];choice[i]=-1;
        for(int j:out[i]){
            const auto& m=moves[j];const auto& z=suffix[m.to];
            Line v{m.value+z.value,m.x.bill+z.bill,m.change+z.delta};
            if(lag(mu,v)>lag(mu,best))best=v,choice[i]=j;
        }
    }
    if(suffix[0].bill+current.bill<=capB&&logscore(suffix[0])>record){
        Seq ids;
        for(int i=0;i<n;){
            int j=choice[i];
            if(j<0){++i;continue;}
            ids.push_back(j);i=moves[j].to;
        }
        materialize(ids,suffix[0]);
    }
    return suffix[0].bill;
}
double packingPrice=0;
void pack(){
    if(moves.empty()||q0<=0)return;
    for(int i=0;i<n;++i)out[i].clear();
    sort(moves.begin(),moves.end(),[](const Move& i,const Move& j){
        return tie(i.a,i.b,i.change.gain,i.change.risk,i.x.bill)
             < tie(j.a,j.b,j.change.gain,j.change.risk,j.x.bill);
    });
    moves.erase(unique(moves.begin(),moves.end(),[](const Move& i,const Move& j){
        return tie(i.a,i.b,i.change.gain,i.change.risk,i.x.bill)
            == tie(j.a,j.b,j.change.gain,j.change.risk,j.x.bill);
    }),moves.end());
    totalMoves+=moves.size();
    for(int i=0;i<int(moves.size());++i)out[moves[i].a].push_back(i);
    I64 allowance=capB-current.bill;
    double l=0,h=q0*invB;
    if(optimize(0)>allowance){
        while(optimize(h)>allowance){
            l=h;h*=2;
            if(sec()>timeLimit)throw Expired();
        }
        for(int rep=0;rep<18;++rep){
            if(optimize((l+h)*.5)>allowance)l=(l+h)*.5;else h=(l+h)*.5;
            if(sec()>timeLimit)throw Expired();
        }
    }else h=0;
    optimize(h);packingPrice=h;
    // Exact suffix minimum bill; the gain interval is conservative.
    minimum[n]=lowerGain[n]=upperGain[n]=0;
    for(int i=n-1;i>=0;--i){
        minimum[i]=minimum[i+1];lowerGain[i]=lowerGain[i+1];upperGain[i]=upperGain[i+1];
        for(int j:out[i]){
            const auto& m=moves[j];
            minimum[i]=min(minimum[i],minimum[m.to]+m.x.bill);
            lowerGain[i]=min(lowerGain[i],lowerGain[m.to]+m.change.gain);
            upperGain[i]=max(upperGain[i],upperGain[m.to]+m.change.gain);
        }
    }
    vector<Path> accepted;
    vector<vector<Path>> pool(n+1);
    pool[0].push_back({{},-1,-1});
    int queued=1;
    for(int i=0;i<=n;++i){
        if(queued>350000||sec()>timeLimit)throw Expired();
        auto& row=pool[i];
        sort(row.begin(),row.end(),[](const Path& a,const Path& b){
            if(a.data.bill!=b.data.bill)return a.data.bill<b.data.bill;
            return a.data.value>b.data.value;
        });
        queued-=row.size();
        // For any suffix gain, log score differences of two labels are
        // monotone in that gain. Compare at both endpoints.
        map<double,double> alive;
        vector<Path> kept;
        for(const auto& x:row){
            auto v=x.data;
            double reg=v.delta.risk/500000.+v.bill*invB;
            double lo=log(max(1e-9,q0+v.delta.gain+lowerGain[i]))-reg;
            double hi=log(max(1e-9,q0+v.delta.gain+upperGain[i]))-reg;
            auto at=alive.lower_bound(lo);
            if(at!=alive.end()&&at->second>=hi)continue;
            while(at!=alive.begin()&&prev(at)->second<=hi)alive.erase(prev(at));
            alive[lo]=hi;
            kept.push_back(x);
        }
        vector<Path>().swap(row);
        if(i==n){
            for(auto& x:kept)if(logscore(x.data)>record+1e-14){
                Seq ids;
                for(Path z=x;z.parent>=0;z=accepted[z.parent])if(z.id>=0)ids.push_back(z.id);
                reverse(ids.begin(),ids.end());
                materialize(ids,x.data);
            }
            break;
        }
        if(kept.size()>192){
            auto cmp=[&](const Path& x,const Path& y){return lag(h,x.data)>lag(h,y.data);};
            nth_element(kept.begin(),kept.begin()+192,kept.end(),cmp);
            kept.resize(192);
        }
        for(const auto& x:kept){
            int parent=accepted.size();accepted.push_back(x);
            auto add=[&](int to,int id,Line v){
                if(v.bill+minimum[to]>allowance)return;
                if(lag(h,v)+lag(h,suffix[to])+h*allowance+1e-6<q0*record)return;
                pool[to].push_back({v,parent,id});++queued;
            };
            add(i+1,-1,x.data);
            for(int id:out[i]){
                ++combinations;
                const auto& m=moves[id];
                add(m.to,id,{x.data.value+m.value,x.data.bill+m.x.bill,x.data.delta+m.change});
            }
            if(queued>350000)throw Expired();
        }
    }
}
