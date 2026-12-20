    // Joint cut-event law for a valid ideal.  R_i implies R_j on i<j.
    void orderPrice(int t){
        if(t+1==n)return;
        float q[M]{},x[M]{};
        for(int i=0;i<n;++i)q[i]=min(1.,exp(late[t+1][i]/(tau*slope)));
        for(auto&e:dag){
            int a=e.a,b=e.b;
            if(q[a]<.0001||q[b]>.9999)continue;
            float gap=max(.012f,q[b]-q[a]);
            x[a]+=logf(1+(1-q[b])/gap);
            x[b]-=logf(1+q[a]/gap);
        }
        for(int i=0;i<n;i++){
            float z=slope*tau*x[i];
            future[i]+=z;target[i]-=z;
        }
    }
