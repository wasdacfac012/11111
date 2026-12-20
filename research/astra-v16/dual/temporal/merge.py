from pathlib import Path
s=Path('openTime.cpp').read_text().replace('float out[M],in[M];float value;','float out[M],in[M],square[M];float value;')
s=s.replace('       makeEvents();','       beginNorm();makeEvents();')
a=s.index('    inline float rowCondition(');b=s.index('    // Fixed point',a)
inc=Path('../tree/smooth.inc').read_text().replace('denom(startFlow.out[tail],startFlow.square[tail])','(startFlow.out[tail]*startFlow.out[tail])')
inc=inc.replace('       double actual=0;', '''       double actual=0;
       for(int tt=0;tt<=n;++tt)actual-=.5*log(denom(startFlow.out[tt],startFlow.square[tt])/(startFlow.out[tt]*startFlow.out[tt]));''')
inc=inc.replace('denom(s,z)/denom(startFlow.out[i],startFlow.square[i])','denom(s,z)/(startFlow.out[i]*startFlow.out[i])')
s=s[:a]+inc+s[b:]
s=s.replace('''float old=v.out[i],z=eps;
              for(auto r:row)if(r.x==n||m.has(due[r.x]))z+=r.w*v.in[r.x];
              v.value+=logf(z/old);v.out[i]=z;''','''float old=denom(v.out[i],v.square[i]),z=eps,z2=eps*eps;
              for(auto r:row)if(r.x==n||m.has(due[r.x])){
                 float a=r.w*v.in[r.x];z+=a;z2+=a*a;
              }
              v.value+=.5f*logf(denom(z,z2)/old);v.out[i]=z;v.square[i]=z2;''')
s=s.replace(' for(int trial=0;trial<40&&', ''' int waves=40;
#ifdef WORK
 if(getenv("WAVES"))waves=max(1,atoi(getenv("WAVES")));
#endif
 for(int trial=0;trial<waves&&''')
assert 'waves=40' in s and 'v.square[i]=z2' in s
Path('coupled.cpp').write_text(s)
