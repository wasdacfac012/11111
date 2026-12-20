from pathlib import Path
r=Path('phase15/exchange')
s=(r/'sparse.cpp').read_text()
s=s.replace('Mtrace=19500000','Mtrace=33000000')
s=s.replace('int back[Mtrace];unsigned short item[Mtrace];','int back[Mtrace],tr0[N];\nW forbidden[N][N][8],allowByTime[N][8],suffix[N][8];')
s=s.replace('back[top]=p;item[top]=j;', 'back[top]=(p<<9)|j;').replace('dest.last,top++,j','dest.last,nl,j').replace('dest.last=nl++;','dest.last=nl++;++top;')
s=s.replace('labels[0][0]={0,-1,-1,n};','labels[0][0]={0,-1,0,n};')
s=s.replace('int size=ns;ns=nl=0;', 'tr0[currentTime]=top;int size=ns;ns=nl=0;')
s=s.replace('z[t]=order[item[p]];p=back[p];','int h=back[tr0[t]+p];z[t]=order[h&511];p=h>>9;').replace('if(p!=-1)','if(p!=0)')
s=s.replace('for(int i=0;i<ncand[currentTime];i++){\n      int j=roots[currentTime][i];\n      if(!has(j))add(s,j,false);\n    }','''for(int i=0;i<(n+63)/64;i++){
      W mask=allowByTime[currentTime][i] & ~suffix[ends[cnt-1]][i];
      if(cnt>=3)mask&=~forbidden[ends[0]][ends[1]][i];
      if(cnt>=5)mask&=~forbidden[ends[2]][ends[3]][i];
      for(;mask;mask&=mask-1){
        int j=i*64+__builtin_ctzll(mask);
        bool unvisited=(j>=ends[cnt-1])||(cnt>=3&&j>=ends[0]&&j<ends[1])||(cnt>=5&&j>=ends[2]&&j<ends[3]);
        if(unvisited)add(s,j,false);
      }
    }''')
s=s.replace('  slot=0;ns=1;', '''  for(int j=0;j<n;j++){
    for(int h=0;h<n;h++)if(preds[order[j]][order[h]])forbidden[h][h+1][j>>6]|=W(1)<<(j&63);
    for(int t=low[j];t<=high[j];t++)allowByTime[t][j>>6]|=W(1)<<(j&63);
  }
  for(int l=0;l<n;l++)for(int y=l+2;y<=n;y++)for(int i=0;i<8;i++)forbidden[l][y][i]=forbidden[l][y-1][i]|forbidden[y-1][y][i];
  for(int l=0;l<=n;l++)for(int i=0;i<8;i++)suffix[l][i]=forbidden[l][n][i];
  slot=0;ns=1;''')
(r/'packed.cpp').write_text(s)
