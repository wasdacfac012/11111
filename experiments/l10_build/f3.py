# Fresh L10 build. Filter operationally impossible cut partners before using a candidate slot.
rep('namespace routing{', '#pragma GCC optimize("O3")\nnamespace routing{')
rep('int count=min(18,int(ranks.size()));','int count=min(freeRun?18:36,int(ranks.size()));')
rep('bool runway=!flat&&!freeRun&&ready*7>=n;', '''bool runway=!flat&&!freeRun&&ready*7>=n;
bool extra=flat&&!freeRun&&ready*6>=n;''')
rep('if(runway&&tries%9){','if((runway&&tries%9)||(extra&&tries%4==1&&z<4)){')
rep('int reach=z?(z<3?5:4):8;', 'int reach=extra?(z?3:5):z?(z<3?5:4):8;')
rep('if(z)bits&=1u|(7u<<max(0,len-2));','if(extra)bits&=7u<<max(0,len-2);else if(z)bits&=1u|(7u<<max(0,len-2));')
rep('if(abs(i-k)<2||seen[i])return;', 'if(abs(i-k)<2||seen[i])return;')
rep('if(k)for(int v:outE[p.seq[k-1]]){\nadd(p.pos[v],true);','''if(k)for(int v:outE[p.seq[k-1]]){
int ii=p.pos[v];
if constexpr(mode==0)if(ii>k&&Lo[v]>k){
 // A wrap around the current cut can still be useful if the other block moves left.
 if(Hi[p.seq[k-1]]<ii-1)continue;
}
add(ii,true);''')
rep('if(k<n)for(int v:inE[p.seq[k]]){\nadd(1+p.pos[v],false);','''if(k<n)for(int v:inE[p.seq[k]]){
int ii=p.pos[v]+1;
if constexpr(mode==0)if(ii<k&&Hi[v]<k-1&&Lo[p.seq[k]]>ii)continue;
add(ii,false);''')
rep('if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}', '''if(i<=k)continue;
bool offered=false;
int hi=min({L,n-i,Hi[p.seq[k]]-k});
for(int w=1;w<=hi;w++){
 if(Lo[p.seq[i+w-1]]>k+w-1)break;
 push(k,i,i+w);offered=true;
}
if(Hi[p.seq[k-1]]>=i-1)for(int w=1;w<=min(3,k);w++){
 if(Lo[p.seq[k]]>k-w)break;
 push(k-w,k,i);offered=true;
}
if(!offered)continue;''')
rep('if(i<k)for(int w=1;w<=L;w++){push(i-w,i,k);if(w<4)push(i,k,k+w);}', '''if(i>=k)continue;
bool offered=false;
int hi=min({L,i,i-Lo[p.seq[i]]});
for(int w=1;w<=hi;w++){
 if(Hi[p.seq[i-w]]<k-w)break;
 push(i-w,i,k);offered=true;
}
if(Lo[p.seq[k]]<=i)for(int w=1;w<=min(3,n-k);w++){
 if(Hi[p.seq[i]]<i+w)break;
 push(i,k,k+w);offered=true;
}
if(!offered)continue;''')
rep('double keepOpen=.81+.14*roll();', '''double keepOpen=.81+.14*roll();
if(extra&&tries%4==1)keepOpen*=.90;''')
# Preserve full objective ordering between simultaneous improvements.
rep('if(tsol.util()>champion+1e-13)val=1e10;', 'if(tsol.util()>champion+1e-13)val=1e4+tsol.util();')
rep('if(exact.util()>champion+1e-13)val=1e10;', 'if(exact.util()>champion+1e-13)val=1e4+exact.util();')
