from pathlib import Path
src=Path('clock.cpp').read_text()
src=src.replace('int last,trace;', 'int last,trace,used;')
src=src.replace('z.s+=mass[j];z.last=j;', 'z.s+=mass[j];z.used+=span[j];z.last=j;')
src=src.replace('''            float cost=score+o.factor+eta*(pen[t][j]-charge(j,x.s));
            if(prediction&&t+1<n)cost+=continuation(x.rem,j);''',
'''            int q=x.used;
            double v=suffix[q*n+j];
            double term=price[j]+eta*minPen[j];
            double avoid=0;
            if(v>0){
                term+=tau*(log(v)+baseclock[q]-yclock[q*n+j]-baseclock[2*t]);
                if(t+1<n){
                   auto action=tape.data()+q*Eclock;
                   for(int a=offset[j];a<offset[j+1];a++)
                      if(!x.rem.has(due[arcs[a].j]))avoid+=action[a];
                }
            }else term-=18*tau;
            float cost=score+arcWeight(x.last,j)+term-eta*charge(j,x.s)-future[j];
            cost+=prediction*tau*remaining(avoid/1.04);''')
src=src.replace('if(prediction)predictive(t);','')
src=src.replace('double v=suffix[q*n+j];','double v=suffix[q*n+j];')
src=src.replace('bool trainClock(double beta,double temp,double pressure,int count,double stop){','''double clockPrice[M]={},oldTau=0;
    bool trainClock(double beta,double temp,double pressure,int count,double stop){''')
src=src.replace('pairPrior();if(!initClock(16))return false;', '''pairPrior();if(!initClock(16))return false;
       if(oldTau>0){
          for(int i=0;i<n;i++)price[i]=.82*clockPrice[i]+.18*price[i];
          count=3;
       }else count=8;''')
src=src.replace('copy_n(bp,n,price);if(clockPass(true)<-1.e70)return false;', 'copy_n(bp,n,price);copy_n(bp,n,clockPrice);oldTau=tau;if(clockPass(true)<-1.e70)return false;')
src=src.replace('double theta=trial%3==0?1.:trial%3==1?.8:1.3;', 'double theta=1.;')
src=src.replace('theta*=.74;if(trial>=2)theta=.49+.25*roll();', 'theta*=.74;')
src=src.replace('    // Non-backtracking,', '    // Non-backtracking,')
Path('adaptive.cpp').write_text(src)
