from pathlib import Path
root=Path(__file__).resolve().parent
s=(root/'prox.cpp').read_text().replace(' double t=sec();decode(width,mode,3.95);',''' // Conditional prior normalization for rank comparisons, not for dual pricing.
 static Row prior[N];
 fill_n(prior[n].begin(),n,neg);
 for(int t=n-1;t>=0;t--)for(int u=0;u<n;u++){
    double x=Lo[u]<=t&&t<=Hi[u]?prior[t+1][nxt[u]]-historyCost[t][u]:neg;
    prior[t][u]=plusT(x,prior[t+1][u]);
    if(chainV[t][u]>neg/2&&prior[t][u]>neg/2)chainV[t][u]-=prior[t][u];
 }
 double t=sec();decode(width,mode,3.95);''')
(root/'conditional.cpp').write_text(s)
s=(root/'entropy_test.py').read_text().replace("'entropy.csv'","'conditional.csv'").replace("'entropy.zip'","'conditional.zip'").replace("['single','fraction','local','prox']","['conditional']").replace("m!='prox'","m!='conditional'")
(root/'conditional_test.py').write_text(s)
