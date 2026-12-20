from pathlib import Path
D=Path(__file__).resolve().parent
p=(D/'orient.cpp').read_text()
p=p.replace('L fit(int rounds', '#include "lift.inc"\nL fit(int rounds')
p=p.replace('Match m(n+1);best=final_integer(m);','Match m(n+1);best=final_integer(m);VD bestx=x;')
p=p.replace('L l=final_integer(m);best=min(best,l);','L l=final_integer(m);if(l<best){best=l;bestx=x;}')
p=p.replace(' return best;\n}', ''' x=bestx;
 L plain=final_integer(m);assert(plain==best);
 for(L cutoff:{1000000LL,4000000LL}){
    L reduction=improve(m,cutoff);
    best=min(best,plain-reduction);
    cerr<<" new "<<exact::show(exact::ub(H,best))<<" "<<sec()<<"\\n";
 }
 return best;
}''')
p=p.replace(' setup();if(dim',' if(argc>5)cert=av[5];setup();if(dim')
(D/'lift.cpp').write_text(p)
