"""PRE-REGISTERED (third). pairs_blind and pairs_blind2 failed their criterion; pairs_diag shows why: entries of P are good to 1e-5..1e-4 at N=9, but |1-x11x22/(x12x21)| is 1e-5..5e-4 there (z_N near 1/2, both entries carried by one theta level).
Claim: for even N and small t (z_N near 0) the determinant is well conditioned and |log misfit| of det P_l/det P_0 falls from N=4 to N=10 and is < 5e-3 at N=10 in every case with cond = |1-x11x22/(x12x21)|^{+-} > .05. Values with cond <= .05 are listed and not counted.
Not separately claimed: small-N agreement with the limiting shift."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from pairs_blind2 import job as job2,conf2,lift
from hp_hex import *
def cond(tau,t,N):
    ctx.prec=300; h=HP(tau,t); o={}
    for c,(bs,ws) in conf2(N).items(): P=approx(h,N,bs,ws,[(0,0,0)],0); x=abs(float((P[0,0]*P[1,1]/(P[0,1]*P[1,0])).real)); o[c]=abs(1-min(x,1/x))
    return o
def job(a): return job2(a),cond(*a[:3])
if __name__=='__main__':
    # N=4 dropped: the two dents of configuration A coincide there
    P=((.3,.1),(.3,-.15),(.45,.1),(.45,-.15)); Ns=(6,8,10); J=[(tau,t,N,.8) for N in Ns[::-1] for tau,t in P]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(job,J)))
    for tau,t in P:
        for c in "ABC": r=[(R[tau,t,N,.8][0][c],R[tau,t,N,.8][1][c]) for N in Ns]; print("tau",tau,"t",t,"config",c,"R",' '.join("%.4f"%x[0][0] for x in r),"| log misfit, formula",' '.join("%+.0e"%x[0][1] for x in r),"| no shift",' '.join("%+.0e"%x[0][2] for x in r),"| cond",' '.join("%.2f"%x[1] for x in r),flush=True)
