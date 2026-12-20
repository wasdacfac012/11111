from pathlib import Path
s=Path('baseline.cpp').read_text()
s=s.replace('int colcount=0;','int colcount=0;\nint mode=1;')
s=s.replace('float incoming[W],delta[W],offset[W];','''float incoming[W],delta[W],outgoing[W]; int more[W],kmore;U nextD,extraPred[W];
 float before[W];int rank;
 float bridge(int b,U ready,U x){
   if(rank+1==n)return red[id[b]][n]-.5f*outgoing[b];
   int i=id[b]; float m=BIG;
   U active=ready&~bit(b),rest=x&disabled[b];
   EACH(we,c,rest)if(!(pred[c]&(x^bit(b))))active|=bit(c);
   if(nextD&x&~bit(b))active&=nextD;
   EACH(it,c,active) m=min(m,red[i][id[c]]-.5f*incoming[c]);
   if(!(nextD&x&~bit(b)))for(int a=0;a<kmore;a++)if(!(extraPred[a]&(x^bit(b))))m=min(m,red[i][more[a]]-.5f*before[a]);
   return m-.5f*outgoing[b];
 }''')
s=s.replace('m=0;\n   EACH(it,b,mask)', '''m=0;rank=t;nextD=0;kmore=0;
   for(int j=0;j<n;j++)if(Lo[j]==t+1){
    int a=kmore++;more[a]=j;extraPred[a]=0;before[a]=0;
    EACH(it,b,mask)if(preds[j][id[b]])extraPred[a]|=bit(b);
   }
   EACH(it,b,mask)''')
s=s.replace('pred[b]=f;', '''pred[b]=f;disabled[b]=0;
     EACH(jt,c,mask)if(preds[id[c]][i])disabled[b]|=bit(c);
     if(Hi[i]==t+1)nextD|=bit(b);''')
s=s.replace('if(f.b>=0)delta[f.b]-=I;', '''if(f.b>=0){delta[f.b]-=I;incoming[f.b]=I;outgoing[f.b]=O;}''')
s=s.replace('U available=force?force:x;float pot=', '''U ready=0;
   EACH(vv,bb,x)if(!(ly.pred[bb]&x))ready|=bit(bb);
   U available=force?(force&ready):ready;float pot=''')
s=s.replace('int z=mix(x^', '''if(mode)w+=ly.bridge(b,ready,x);
     int z=mix(x^''')
s=s.replace('if(!init()||','mode=argc>5?atoi(argv[5]):1;\n if(!init()||')
s=s.replace('if(used==~U(0))return false;','if(used==~U(0))return false;')
s=s.replace('for(int i=0;i<(int)states.size();i++){','''float threshold=1e25;
  for(int i=0;i<(int)states.size();i++){''')
s=s.replace('if(mode)w+=ly.bridge(b,ready,x);','''if(w>threshold)continue;
     if(mode)w+=ly.bridge(b,ready,x);
     if(w>threshold)continue;''')
s=s.replace('auto &d=map[z]; if(d.stamp!=t){','''auto &d=map[z]; if(d.stamp!=t){''')
s=s.replace('    ns++;\n   }','''    ns++;
   }
   if((i&511)==511&&next.size()>(size_t)maxwidth*2){
     vector<float> vals;vals.reserve(next.size());
     for(auto &v:next)vals.push_back(v.val);
     nth_element(vals.begin(),vals.begin()+maxwidth,vals.end());
     threshold=vals[maxwidth];
   }''')
s=s.replace('const float BIG=1e8f;', 'const float BIG=1e7f;')
Path('bridge.cpp').write_text(s)
