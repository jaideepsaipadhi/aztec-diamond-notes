"""Column of K^{-1} by banded elimination with partial pivoting in 100-digit arithmetic (slow, independent reference)."""
import sys,time
from dressed3 import *
def column(tau,t,a,w):
    old=ctx.dps; ctx.dps=100; h=H(tau,t); X=Hex(Hx(tau,t),a); W=[tuple(int(v) for v in x) for x in X.W]; B=[tuple(int(v) for v in x) for x in X.B]; ib={b:i for i,b in enumerate(B)}; n=len(W); d=lambda m:sum(A6[k]*int(m[k]) for k in range(3)); I_=((1,0,0),(0,1,0),(0,0,1)); add=lambda x,y:tuple(p+q for p,q in zip(x,y)); E={}; T={}
    def th(f):
        k=sum(f[m]*(2*m+1) for m in range(3))
        if k not in T: T[k]=h.th(h.t+acb(d(f))).real
        return T[k]
    rows=[]
    for r,v in enumerate(W):
        q={}
        for i,j in ((0,1),(1,2),(2,0)):
            b=add(add(v,I_[i]),I_[j])
            if b in ib: q[ib[b]]=h.E(A6[i],acb(A6[j])).real/(th(add(v,I_[i]))*th(add(v,I_[j])))
        rows.append((q,arb(1) if v==w else arb(0)))
    bw=max(abs(r-c) for r,(q,_) in enumerate(rows) for c in q)
    for c in range(n):
        p=max(range(c,min(n,c+bw+1)),key=lambda r:abs(float(rows[r][0].get(c,0)))); rows[c],rows[p]=rows[p],rows[c]; q,y=rows[c]; pv=q[c]
        for r in range(c+1,min(n,c+bw+1)):
            Q,Y=rows[r]
            if c in Q:
                f=Q.pop(c)/pv
                for k,v in q.items():
                    if k!=c: Q[k]=Q.get(k,arb(0))-f*v
                rows[r]=(Q,Y-f*y)
    x=[arb(0)]*n
    for c in range(n-1,-1,-1): q,y=rows[c]; x[c]=(y-sum((v*x[k] for k,v in q.items() if k!=c),arb(0)))/q[c]
    ctx.dps=old; return {b:float(x[i]) for i,b in enumerate(B)},max(float(v.rad()) for v in x)
if __name__=="__main__":
    tau=float(sys.argv[1]); t=.23; w=(0,-1,0)
    for A in sys.argv[2:]:
        a=tuple(int(x) for x in A.split(',')); T0=time.time(); g,rad=column(tau,t,a,w); t1=time.time()-T0; X=Hex(Hx(tau,t),a); far=[b for b in g if max(map(abs,b))<=3]; G=np.array([g[b] for b in far]); old=X.solve([w],[(b,0) for b in far]); D=round(a[1]*.42); r=[]
        for x in ((D,0,-D),(0,D,-D),(-D,0,D),(0,-D,D),(D,-D,0),(-D,D,0)): P=cols(tau,t,a,w,far,np.array(x),sigmas=(0,1),M=3*a[0]+24); r.append((abs(P[1]-G).max()/abs(G).max(),x,abs(P[0]-G).max()/abs(G).max()))
        print("RES tau",tau,"a",a,"F(th) %.2f"%crit(a,tau)[1],"rad %.0e"%rad,"| old reference off by %.1e"%(abs(old-G).max()/abs(G).max()),"| dressed: best %.1e; all"%min(r)[0]," ".join("%.0e"%v[0] for v in r),"| plain: best %.1e"%min(v[2] for v in r),"| elimination %.0fs"%t1,flush=True)
