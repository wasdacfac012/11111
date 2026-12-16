# Original L10 decisions. Reuse equivalent low-level kernels only.
exec(P('f2.py').read_text())
rep('for(int y=0;y<B;y++)testPair(left[x],right[y]);','''int mid=min(k,h),i=a[x];
if(i<k){
 for(int y=max(0,i-k+mid+1);y<mid;y++)testPair(left[x],right[y]);
}else{
 for(int y=0;y<mid;y++)testPair(left[x],right[y]);
 for(int y=mid+i-k;y<r;y++)testPair(left[x],right[y]);
}
for(int y=r;y<B;y++)testPair(left[x],right[y]);''')
rep('rebuild(a,d);value=trial;cap=src.cap;', '''if(b==c){
 const Prefix* __restrict__ old=src.pref;
 Prefix* __restrict__ dst=pref;
 int s=old[a].tok-old[b].tok, t=old[a].fee-old[b].fee;
 for(int i=1;i<=d-b;i++)dst[a+i]={old[b+i].tok+s,old[b+i].fee+t};
 s=old[d].tok-old[b].tok;t=old[d].fee-old[b].fee;
 for(int i=1;i<=b-a;i++)dst[a+d-b+i]={old[a+i].tok+s,old[a+i].fee+t};
 for(int i=a;i<d;i++)pos[x[i]]=i;
}else rebuild(a,d);
value=trial;cap=src.cap;''')
rep('rotate(begin+a,begin+c,begin+d);\nrotate(begin+a+(d-c),begin+b+(d-c),begin+d);','''int tmp[Max],*x=seq.data();int l=b-a,h=d-c;
memcpy(tmp,x+c,h*sizeof(int));
memcpy(tmp+h,x+a,l*sizeof(int));
memmove(x+a+h,x+b,(c-b)*sizeof(int));
memcpy(x+a,tmp,h*sizeof(int));
memcpy(x+d-l,tmp+h,l*sizeof(int));''')
