from csv import DictReader
def table(k):return list(DictReader(open("audit_"+k+".csv")))
s=table("bound")
print("N",sum(int(r["n"]) for r in s))
for f in ("upper_ap","upper_single","upper_packed"):print(f,sum(float(r[f]) for r in s))
replay=table("replay")
for m in ("0","2","3","4"):
 R=[r for r in replay if r["solver"]==m]
 print(m,*[round(sum(float(r[f]) for r in R),8) for f in ("score","loggain","risk","bill_fraction","total_charge","positive_prefix","packed_stronger","upper_route")])
for w in range(5):
 for m in ("2","3","4"):
    R=[r for r in table("error") if r["quartile"]==str(w) and r["mode"]==m]
    n=sum(int(r["choices"])for r in R)
    print(w,m,n,*[round(sum(float(r[f])*(1 if f.startswith("top") else int(r["choices"])) for r in R)/n,6) for f in ("top1","top3","nll","rank","entropy","maxprob")])
