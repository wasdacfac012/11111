from pathlib import Path
s=Path('replay.inc').read_text()
i=s.index('      if(captured+e.trace.size()')
j=s.index('      return true;',i)
s=s[:i]+'''      // Largest descendant depth in the retained trace forest.
      vector<uint16_t> last(e.trace.size()/2);
      const int lag=32-__builtin_clz(unsigned(max(1,n)));
      int count=0;
      for(int t=e.depth;t>=1;t--){
         int first=e.offset[t]/2,stop=t<e.depth?e.offset[t+1]/2:int(last.size());
         int base=t>1?e.offset[t-1]/2:0;
         for(int i=first;i<stop;i++){
            int k=last[i]=max<uint16_t>(last[i],t);
            if(k>=min(e.depth,t+lag))++count;
            if(t==1)continue;
            for(int a=0;a<2;a++){
               unsigned v=e.trace[2*i+a];if((v&511u)>=unsigned(n))continue;
               int pos=base+(v>>10);
               if(pos>=first)return false;
               last[pos]=max<uint16_t>(last[pos],k);
            }
         }
      }
      if(captured+count>2000000)return false;
      vector<Cut> prior(1),next;
      for(int t=1;t<=e.depth;t++){
         if(sec()>until)return false;
         int first=e.offset[t],stop=t<e.depth?e.offset[t+1]:int(e.trace.size());
         auto&v=set[d.reverse?n-t:t];
         next.resize((stop-first)/2);
         for(int i=first;i<stop;i+=2)if(last[i/2]>=min(e.depth,t+lag)){
            unsigned z=e.trace[i];int x=z&511;
            if(x>=n||int(z>>10)>=int(prior.size()))return false;
            Cut q=prior[z>>10];++q.p[d.axis[x]];
            next[(i-first)/2]=q;
            v.push_back(d.reverse?d.cover->flip(q):q);++captured;
         }
         next.swap(prior);
      }
'''+s[j:]
s=s.replace('set[0].push_back({});set[n].push_back(c.flip({}));','set[0].assign(1,Cut{});set[n].assign(1,c.flip({}));')
Path('lag.inc').write_text(s)
f=Path('chain7.cpp').read_text()
assert f.count(Path('replay.inc').read_text())==1
Path('chain8.cpp').write_text(f.replace(Path('replay.inc').read_text(),s))
