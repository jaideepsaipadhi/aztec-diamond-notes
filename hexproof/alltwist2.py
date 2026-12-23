"""Unrounded values for tau=.6; smallest c_j; log-concavity of the law; dent ratio at large twists l=2.5i, 3i, 3 (exact K^-1 against P_l), one crossing pair (mid-side) and one near pair."""
import numpy as np
from alltwist import law,C
from hexinv import Hx,region,Kmat
from twist import edges_cut
from hp_hex import HP,approx,ctx,acb
cs={}
for N in range(4,13):
    q,F,p=law(.6,.15,N); c=C(.6,.15,N,q,F).real; cs[N]=np.roll(c,16-int(np.argmax(c)))
    if N==12: print("tau .6 min c_j %.1e"%c.min())
print("tau .6 differences N=4..11:",' '.join("%.2e"%abs(cs[N]-cs[N+1]).max() for N in range(4,12)))
for tau,t in ((.45,.1),(.6,.15)):
    p=law(tau,t,8)[2]; p=np.roll(p,16-int(np.argmax(p)))[12:21]; p=np.maximum(p,0); print("log-concave, tau",tau,all(p[i]**2>=p[i-1]*p[i+1]-1e-13 for i in range(1,8)))
ctx.prec=400
for tau,t in ((.45,.1),(.45,.3)):
    H=HP(tau,t); h=Hx(tau,t)
    for l in (2.5j,3j,3.):
        o=[]
        for N in (4,6,8,10):
            B,W=region(N); K=Kmat(h,N,B,W).astype(complex); Kl=K.copy()
            for i,j in edges_cut(W,B): Kl[i,j]*=np.exp(l)
            m=(N-1)//2; k=max(1,round(N/8)); r=[]
            for b,w in (((N,-m,1-N+m),(-N,m,N-1-m)),((N,-N+1+k,-k),(N-1-k,-N,k))):
                e=np.eye(len(W))[W.index(w)]; ex=np.linalg.solve(Kl,e)[B.index(b)]/np.linalg.solve(K,e)[B.index(b)]; P=[complex(approx(H,N,[b],[w],[(0,0,0)],x)[0,0].mid()) for x in (acb(-l.real,-l.imag) if isinstance(l,complex) else -l,0)]; th=P[0]/P[1]
                r.append(min(abs(ex/th*np.exp(l*j)-1) for j in range(-3,4)))
            o.append(r)
        print("tau",tau,"t",t,"l",l,"rel. error N=4,6,8,10: crossing",' '.join("%.0e"%x[0] for x in o),"| near",' '.join("%.0e"%x[1] for x in o),flush=True)
