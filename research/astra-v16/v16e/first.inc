    // Maximize the first tangent with the original bill term only.
    // Lexicographically minimize the bill among all maximizers.
    // The additional multiplier is zero and H must be a positive integer.
    I64 exactFirst(){
        using J=__int128_t;
        check();++passes;
        I64 h=I64(H);
        if(h<=0||double(h)!=H)throw logic_error("nonintegral tangent");
        const J neg=-(J(1)<<120),base=J(500000)*h;
        vector<J> val(edges.size(),neg);
        for(int i=int(edges.size())-1;i>=0;i--){
            if((i&8191)==0)check();
            int x=edges[i].job;
            const auto& node=nodes[edges[i].to];
            J best=neg;int next=-1;I64 cost=0;
            if(node.from==node.to&&int(node.used.count())==n)best=0;
            for(int j=node.from;j<node.to;j++){
                if(val[j]==neg)continue;
                Link a=arc[x][edges[j].job];
                J gain=J(capB)*(500000LL*a.gain-h*a.risk);
                J z=val[j]+gain;
                if(z>best||(z==best&&value[j].bill<cost)){
                    best=z;cost=value[j].bill;next=j;
                }
            }
            if(best==neg)continue;
            val[i]=best-base*edges[i].cost;
            value[i].bill=cost+edges[i].cost;
            value[i].arg=next;
        }
        steps+=turns;
        if(val[0]==neg)throw Stop();
        value[0].score=double(val[0])/(500000.*capB);
        I64 real=value[0].bill+fixedBill;
        if(real<=capB){
            Seq p;
            for(int i=value[0].arg;i>=0;i=value[i].arg)p.push_back(edges[i].job);
            if(eval(p).bill!=real)throw logic_error("exact first bill mismatch");
            accept(p);
        }
        return real;
    }
