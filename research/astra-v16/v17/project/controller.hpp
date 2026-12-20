namespace control {
using warm_single::champion;
using warm_single::take;
struct Controller {
    Profile shape;
    const double limit;
    const uint64_t seed;
    bool proven=false,sparse=false,generalUsed=false;
    string stages,source="none";
    explicit Controller(double t,uint64_t s):limit(t),seed(s){}
    bool valid()const{return champion.lo>=0;}
    double remaining()const{return limit-sec();}
    template<typename F>void stage(const char* label,F&& f){
        if(proven||remaining()<.012)return;
        auto before=champion.p;
        if(!stages.empty())stages+=",";
        stages+=label;
        try{f();}catch(const bad_alloc&){stages+="(memory)";}
        catch(const exception& e){cerr<<label<<" "<<e.what()<<"\n";stages+="(exception)";}
        if(before!=champion.p)source=label;
        if(proven&&!valid())proven=false;
#if defined(__GLIBC__)
        malloc_trim(0);
#endif
    }
    void seedPath(){
        // Saturated deadline intervals prevent sacrificing the only free slot.
        bitset<Max> todo;
        int count[Max]={};
        for(int j=0;j<n;j++){todo.set(j);++count[Hi[j]];}
        Seq p;p.reserve(n);
        for(int t=0;t<n;t++){
            int stop=n-1;
            for(int h=t,sum=0;h<n;h++)if((sum+=count[h])>=h-t+1){stop=h;break;}
            int b=-1;
            for(int j=0;j<n;j++)if(todo[j]&&Lo[j]<=t&&Hi[j]<=stop&&(preds[j]&todo).none()){
                if(b<0||flip(job[j],job[b])>0||(flip(job[j],job[b])==0&&Hi[j]<Hi[b]))b=j;
            }
            if(b<0)break;
            --count[Hi[b]];todo.reset(b);p.push_back(b);
        }
        take(p);take(topo);
        proven=valid()&&shape.family==Family::Forced;
    }
    void fallback(bool polish,double until){
        if(generalUsed||until-sec()<.135)return;
        stage(polish?"refine":"general",[&](){
            generalUsed=true;
            pace.start(until);
            warm_single::general(until,seed,polish);
        });
    }
    void waves(const char* label,int (*solve)(double,uint64_t),double until){
        if(until-sec()<.16)return;
        stage(label,[&](){
            pace.start(until);
            kernel::reset(until-sec(),seed);
            solve(kernel::limit,seed);
            if(kernel::valid())take(kernel::ans);
            if(pace.switched)stages+="(yield)";
        });
    }
    void run(){
        shape.inspect();
        stage("seed",[&]{seedPath();});
        if(proven)return;
        if(shape.width<=16&&remaining()>.20){
            double allowance=min(.52,.25*limit);
            if(n<=12)allowance=.65*limit;
            stage("sparse",[&]{
                proven=warm_single::sparse_pass(min(limit-.12,sec()+allowance));
                sparse=astra_chain::sparseUsed;
            });
        }
        if(proven)return;
        double reserve=valid()?(sparse?.72:shape.width<=4?.94:0.):0.;
        double until=limit-.054-min(reserve,max(0.,remaining()-.28));
        switch(shape.family){
        case Family::Window:
            if(remaining()>1.30)stage("windows",[&]{
                if(horizon::init()){horizon::candidate(until-.048);take(horizon::best);}
            });
            break;
        case Family::Tight:{
            bool specialized=false;
            if(remaining()>2.50)stage("order",[&]{
                bool active=false;
                auto order=weight_trial::solve(until-.01,seed,active);
                if(active&&!order.empty()){specialized=take(order)&&!dag::fallback;}
            });
            if(!specialized)waves("tight",tight_engine::solve,until);
            if(tight_engine::limited&&valid()&&remaining()>.095)stage("recover",[&]{
                auto h=make_unique<restore::Chart>(seed);h->run(champion.p,limit-.06,5);take(h->p);
            });
            break;
        }
        case Family::Equal:waves("equal",equal_engine::solve,until);break;
        case Family::Open:waves("open",open_engine::solve,until);break;
        case Family::Chains:waves("chains",chains_engine::solve,until);break;
        default:fallback(false,until);break;
        }
        // Reuse the best legal permutation after any primary solver, even on early exit.
        if(remaining()>.15&&sparse){
            stage("certify",[&]{proven=warm_single::sparse_pass(limit-.05,true);});
        }else if(remaining()>.15&&shape.width>=2&&shape.width<=4){
            stage("rolling",[&]{warm_single::rolling(limit-.047);});
        }
        bool refine=valid()&&source!="seed";
        if(!proven&&remaining()>.19)fallback(refine,limit-.048);
    }
    int emit()const{
        if(!valid())return 3;
        auto a=eval(champion.p);if(a.bill>capB)return 3;
        for(int i=0;i<n;i++)cout<<champion.p[i]+1<<(i+1==n?'\n':' ');
        rusage r{};getrusage(RUSAGE_SELF,&r);
        auto den=Q+100000LL*(n-1);
        long double score=(den?100.L*(Q+a.arcs.gain)/den:100.L)*expl(-a.bill/(long double)capB-a.arcs.risk/500000.L);
        cerr<<setprecision(14)<<"{\"family\":\""<<name(shape.family)<<"\",\"mode\":\""<<source
            <<"\",\"stages\":\""<<stages<<"\",\"width\":"<<shape.width<<",\"peak\":"<<shape.peak
            <<",\"span\":"<<shape.span<<",\"smith_ratio\":"<<shape.smith*invB
            <<",\"global_exact\":"<<(proven?"true":"false")<<",\"score\":"<<score
            <<",\"wall\":"<<sec()<<",\"rss_kib\":"<<r.ru_maxrss<<"}\n";
        return 0;
    }
};
}
