"""(C1) with SHIFTED straight loops Re u = a + delta (|delta| < 1/3), delta chosen per loop. Gap = min over the two zeta loops of max_delta min_v F - max over eta loops of min_delta max_v F."""
import numpy as np,sys
from hexinv import Hx,AL,s_
qq=[AL[0],AL[1]+1,AL[2]]; pp=[AL[0]+1,AL[1],AL[2]+1]
D=np.linspace(-.3,.3,121)
for tau in [float(a) for a in sys.argv[1:]]:
    h=Hx(tau,0.); V=np.arange(1,801)*tau/801
    F=lambda x,u:sum(s_[k]*np.log(np.abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u)))+x[k]*np.log(np.abs(h.E(AL[k],u))) for k in range(3))
    o=[]
    for s in (0,.125,.25,.375,.5):
        x=(-s,-s,2*s); U=lambda a:a+D[:,None]+1j*V[None,:]
        z=min(F(x,U(qq[i])).min(1).max() for i in (0,1)); e=max(F(x,U(pp[i])).max(1).min() for i in (0,1))
        dz=[D[F(x,U(qq[i])).min(1).argmax()] for i in (0,1)]; de=[D[F(x,U(pp[i])).max(1).argmin()] for i in (0,1)]
        o.append("s %.3f gap %+.5f dz %s de %s"%(s,z-e,np.round(dz,3),np.round(de,3)))
    print("tau",tau);print("\n".join(o),flush=True)
