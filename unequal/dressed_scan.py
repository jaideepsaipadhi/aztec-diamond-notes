"""best junction: usage tau 'a1,a2,a3' ... ; error against the reference inverse"""
import sys
from dressed3 import *
tau=float(sys.argv[1]); t=.23
for A in sys.argv[2:]:
    a=tuple(int(x) for x in A.split(',')); X=Hex(Hx(tau,t),a); w=(0,-1,0); far=[tuple(int(v) for v in b) for b in X.B if max(map(abs,b))<=3]; g=X.solve([w],[(b,0) for b in far]); D=round(a[1]*.42); M=max(48,3*a[0]+24); r=[]
    for x in ((D,0,-D),(-D,0,D),(0,D,-D),(0,-D,D),(D,-D,0),(-D,D,0)): P=cols(tau,t,a,w,far,np.array(x),sigmas=(0,1),M=M); r.append((abs(P[1]-g).max()/abs(g).max(),x,abs(P[0]-g).max()/abs(g).max()))
    print("RES tau",tau,"a",a,"F(th) %.2f"%crit(a,tau)[1],"| dressed: best %.1e at %s; all"%min(r)[:2]," ".join("%.0e"%v[0] for v in r),"| plain: best %.1e"%min(v[2] for v in r),flush=True)
