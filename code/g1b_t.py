import numpy as np, itertools, pickle
d=pickle.load(open('g1b.pkl','rb')); L=d['L']; myu=lambda eps:(-L@eps)[0]; E=lambda *k: sum(np.eye(8)[i] for i in k)
V=myu(2*E(7,0)-2*E(1,2)); N=24; emeas=0.1340
uD={('row',6):0.76917,('row',5):0.88255,('col',6):0.92197,('col',5):0.03031}
rows=[]
for (lab,p),u in uD.items():
  for q in (7,0):
    for pk in (1,2):
      for Dl in (0,.5):
        for s in (1,-1):
          e=(N*V+Dl-u+myu(E(q)-E(pk)))%1; m=(s*emeas)%1
          err=abs(((e-m)+.5)%1-.5); rows.append((err,lab,p,q,pk,Dl,s,round(e,4)))
rows.sort()
for r in rows[:6]: print("err %.4f D=%s p∞1=%d q01=%d p0k=%d Δ=%.1f s=%d pred %.4f"%r)
print("of",len(rows),"; measured",emeas)
