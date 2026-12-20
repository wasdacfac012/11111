// Extra small-instance test. Rebuild the deletion schedule separately for
// each sampled legal route. Both orientations must lower-bound its residual.
#include "restrict.hpp"
long long dynamicOrders=0,dynamicNodes=0;
void sweep(Model&m,const Seq&p,double full,bool rev){
 ++dynamicOrders;
 contactCalendar.build(road,rev,false);positionCalendar.build(timetable,rev,true);
 struct Point{Bits used;int tail;};vector<Point> cur(1);cur[0].tail=n;
 Live arcDef[2],slotDef[2];
 double paid=0;L ds=0,zs=0;
 for(int t=0;t<n;t++){
    auto &s=cur[0];int x=s.tail,loc=rev?n-1-t:t,y=p[loc];
    auto&f=arcDef[t&1];auto&g=slotDef[t&1];auto&ff=arcDef[1-(t&1)];auto&gg=slotDef[1-(t&1)];
    if(contactCalendar.update(road,t,cur))f.repair(road);
    if(positionCalendar.update(timetable,t,cur))g.repair(timetable);
    int i=rev?y:x,j=rev?x:y,h=rev?road.root[j]:i;
    f.prepare(road,h);g.prepare(timetable,timetable.root[loc]);
    ff.extend(f,road,rev?i:road.root[j],h);gg.extend(g,timetable,y,timetable.root[loc]);
    L d=rev?m.totalD-ds:ds,z=rev?-m.totalY-zs:zs;
    L q=d*(m.Y[i]+m.Y[j])+z*(m.D[i]+m.D[j]);
    paid+=m.cost[i][j]-m.u[i]-m.v[j]+m.alpha*(q-m.floorQ[i][j])
          -slots.a[i]-slots.b[j]-slots.phi[y]-slots.clock[loc];
    double lower=paid+ff.total+gg.total+.5*(rev?slots.entering[y][loc]:slots.leaving[y][loc]);
    assert(lower<=full+1.e-4);
    ++dynamicNodes;ds+=m.D[y];zs+=m.E[y]-ScaleF*job[y].fee;s.used.set(y);s.tail=y;
 }
}
