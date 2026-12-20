from pathlib import Path
d=Path('phase15/exchange')
s=(d/'packed.cpp').read_text()
s=s.replace('int l=ends[i];if(l>=j)break;','int l=ends[i];').replace('int r=(i+1==cnt)?j:min(ends[i+1],j);','int r=(i+1==cnt)?n:ends[i+1];')
s=s.replace('  auto ans=sparse::solve', '''  Seq anchor=order;int mode=getenv("LANES")?atoi(getenv("LANES")):1;
  vector<int> groups(n);int lanes=k+1;
  if(mode==1){for(int x=0;x<n;x++)groups[x]=x%lanes;}
  else if(mode==2){
    Seq sorted=anchor;
    stable_sort(sorted.begin(),sorted.end(),[](int i,int j){return job[i].tok*job[j].fee<job[j].tok*job[i].fee;});
    for(int i=0;i<n;i++)groups[sorted[i]]=i*lanes/n;
    vector<int> q=groups;for(int i=0;i<n;i++)groups[i]=q[anchor[i]];
  }else if(mode==3){
    int size[8]={},lane[N]={};
    for(int t=0;t<n;t++){
      int i=anchor[t],who=min_element(size,size+lanes)-size;
      if(!pre[i].empty())who=lane[pre[i].front()];
      lane[i]=groups[t]=who;++size[who];
    }
  }else if(mode==4){
    int size[8]={},lane[N]={};int saved[8];fill_n(saved,8,-1);
    for(int t=0;t<n;t++){
      int i=anchor[t],who=0,b=-100000000;
      for(int z=0;z<lanes;z++){
        int score=-size[z];
        if(saved[z]>=0&&preds[i][saved[z]])score+=n;
        if(score>b)b=score,who=z;
      }
      saved[who]=i;lane[i]=groups[t]=who;++size[who];
    }
  }
  order.clear();for(int i=0;i<lanes;i++)for(int t=0;t<n;t++)if(groups[t]==i)order.push_back(anchor[t]);
  auto ans=sparse::solve''')
s=s.replace('  if(ans.ok){cerr<<" best=";', '  if(!sparse::steps)order=anchor;cerr<<" lanes="<<mode;\n  if(ans.ok){cerr<<" best=";')
(d/'lanes.cpp').write_text(s)
