"""Finer table incl. white dents. (corrected: ray excluded) White dent on n_2=-N at mirror point: F_w(u) = -F_b(2/3-u); after the mirror the condition reads -A - phi(s) - pas(F_{-ray}-F_b) > 0 in the same two cells."""
from levels_dent import *
for tau in (.1,.2,.3,.45,.6,.8,1.):
    h,re,U,LR,LE=setup(tau); v=1j*tau/2; X=np.log(abs(h.E(0.,1/3+v)))-np.log(abs(h.E(0.,v))); ini=lambda lo,hi:[k for k,r in enumerate(re) if lo<(r-lo)%2+lo<hi]; res=[]
    for x in (-.98,-.95,-.9,-.8,-.7,-.6,-.5):
        xb=(1.,x,-1-x); Fb=LR+sum(xb[k]*LE[k] for k in range(3)); I=ini(-1/6+.005,.5-.0005); k0=max(I,key=lambda k:Fb[0,k]); A=Fb[0,k0]; D=min(pas(Fb,ini(5/6-.02,5/6+.02)),pas(Fb,ini(1.5-.02,1.5+.02)))-A; m=[9,9]
        for sg in (0,1):
            for lo in (1/6,1/2):
                for s in np.linspace(0,.5,6):
                    for ax in (0,2):   # ray with the same label as the dent's chart has no single integral
                      
                        c=np.full(3,-s); c[ax]=2*s; c=c*(1,-1)[sg]; Fw=LR+sum(c[k]*LE[k] for k in range(3)); m[sg]=min(m[sg],(s*X if sg==0 else -s*X)-A+pas(Fb-Fw,ini(lo+.005,lo+1/3-.005)))
        res.append((x,pas(Fb,[k0])-A,D,*m))
    print("tau",tau,"| x: D0, D1, black singles, white singles:",'; '.join("%.2f: %.2f %.3f %.3f %.3f"%r for r in res),flush=True)
