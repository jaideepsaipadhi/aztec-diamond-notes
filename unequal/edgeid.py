"""Edge identity for the trace constant: for b=w+e_i+e_j,  K(w,b) f_{b,w}(u) = s*(L_i(u)-L_j(u)) + C(w,b),  L_k=d/du log E(al_k,u), s=+-1, C independent of u.
Along a straight cut the constants telescope: C(w_m,b_m) is a difference of a bounded face function (partial sums stay bounded)."""
import numpy as np
from jkernel import JK,AL,I3
rng=np.random.default_rng(1)
for tau in (.4,.65,1.):
    S=JK(tau,.1); h=S.h; L=lambda k,u,e=1e-5:(np.log(h.E(AL[k],u+e)/h.E(AL[k],u-e)))/(2*e); U=rng.random(12)+1j*tau*rng.uniform(.08,.42,12); worst=0; sg=set()
    for i,j in ((0,1),(1,2),(2,0)):
        for _ in range(6):
            a,b_=rng.integers(-5,6,2); w=np.array([a,b_,-1-a-b_]); b=w+I3[i]+I3[j]; v=S.K(w,b)*S.f(b,w,U); d=L(i,U)-L(j,U); 
            r=[np.ptp((v-s*d).real)+np.ptp((v-s*d).imag) for s in (1,-1)]; s=1 if r[0]<r[1] else -1; sg.add(s); worst=max(worst,min(r)/np.ptp(abs(d)))
    C=[]                                             # cut edges w=(m,-m-1,0), b=(m+1,-m,0)
    for m in range(400): w=np.array([m,-m-1,0]); b=w+I3[0]+I3[1]; C.append((S.K(w,b)*S.f(b,w,U[:1])-list(sg)[0]*(L(0,U[:1])-L(1,U[:1])))[0])
    C=np.array(C); ps=np.cumsum(C); print("RES tau",tau,"| spread of K f - s(L_i-L_j) over u: %.1e"%worst,"| signs",sg,"| constants along the cut: size %.2f, mean %.1e, max partial sum %.2f"%(abs(C).max(),abs(C.mean()),abs(ps).max()),flush=True)
