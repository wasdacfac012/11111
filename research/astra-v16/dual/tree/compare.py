import csv,sys
def read(p,k):
    return {r['case']:float(r[k]) for r in csv.DictReader(open(p))}
w=csv.writer(sys.stdout)
w.writerow('set,rounds,variant,case,base,score,delta,status'.split(','))
for src,group,count,name in [('base.csv','open',1,k)for k in ('tree','smooth','common','project')]+[('../../open/fixed6.csv','open',6,k)for k in ('ssix','csix')]+[('flat2.csv','flat',1,'flatSmooth')]:
    a=read(src,'candidate' if count==6 else 'score')
    for r in csv.DictReader(open(name+'.csv')):
        b=a[r['case']];s=float(r['score'])
        w.writerow([group,count,name,'V'+r['case'],b,s,round(s-b,10),r['status']])
