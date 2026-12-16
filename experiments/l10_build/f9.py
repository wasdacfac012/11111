# Branch-local exclusions for the directed reconnection beam.
exec(P('f2.py').read_text())
rep('int pending;\ndouble nw12;', 'int pending;\ndouble nw12;\nWeight *history[17];')
rep('info[p.at(k-1)][p.at(k)].mark=stamp;', '''++stamp;
node.history[z]=&info[p.at(k-1)][p.at(k)];
for(int t=0;t<=z;t++)node.history[t]->mark=stamp;''')
rep('auto& item=queue[j];item.pending=p.next;item.nw12=p.tax;', '''auto& item=queue[j];item.pending=p.next;item.nw12=p.tax;
copy_n(layer[p.who].history,z+1,item.history);''')
