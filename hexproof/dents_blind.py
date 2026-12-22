"""PRE-REGISTERED. Black dent (N,-N+1+m,-m) on n_1=N, white dents on n_2=-N (adjacent corner) and n_3=-N. s_b,s_w = saddles of F on the outer oval.
Rule: adjacent pair with s_b < s_w  -> R(l)=1 mod e^{l Z}, error e^{-kappa N} (no shift).  Otherwise R(l)=P_l/P_0 mod e^{l Z} (double integral, shift (s_w-s_b)/2 on the cover), error e^{-kappa N}.
Claimed success: |log misfit| decreases from N=5 to N=9 in every case, and at N=9 the stated alternative beats the other one whenever the two differ by more than .01. No free parameter except the integer."""
import numpy as np,json,sys
from concurrent.futures import ProcessPoolExecutor
from hp_hex import *
from twist import edges_cut
from levels_dent import setup
def saddle(tau,N,n,black):
    h,re,U,LR,LE=setup(tau,nx=4000,ny=1); f=(N*LR+sum(n[k]*LE[k] for k in range(3)))[0]
    r=re; lo,hi=(-1/6,.5) if black else ((1/6,5/6) if n[1]==-N else (5/6,1.5)); I=[k for k in range(len(r)) if lo+.002<(r[k]-lo)%2+lo<hi-.002]; k=(max if black else min)(I,key=lambda k:f[k]); return float((r[k]-lo)%2+lo)
def cases(N):
    r=lambda x:int(round(x*(N-1))); bs=[(N,-N+1+r(x),-r(x)) for x in (1/8,3/8,3/4)]; ws=[(N-1-r(x),-N,r(x)) for x in (1/8,3/8,3/4)]+[(r(1/4),N-1-r(1/4),-N)]; return bs,ws
def job(a):
    tau,t,N,l=a; ctx.prec=420; h=HP(tau,t); B,W=region(N); K=kmat(h,N,B,W); f=arb(l).exp(); Kl=acb_mat(K)
    for i,j in edges_cut(W,B): Kl[i,j]=Kl[i,j]*f
    bs,ws=cases(N); ib={b:i for i,b in enumerate(B)}; iw={w:i for i,w in enumerate(W)}; R=acb_mat([[int(k==iw[w]) for w in ws] for k in range(len(W))]); X0=K.solve(R); X1=Kl.solve(R); o=[]; md=lambda g:(g+l/2)%l-l/2
    for b in bs:
        for q,w in enumerate(ws):
            ex=float((X1[ib[b],q]/X0[ib[b],q]).real); p=float((approx(h,N,[b],[w],[(0,0,0)],-l)[0,0]/approx(h,N,[b],[w],[(0,0,0)],0)[0,0]).real); sb,sw=saddle(tau,N,b,True),saddle(tau,N,w,False); none=(w[1]==-N and sb<sw)
            o.append((b,w,sb,sw,none,ex,md(np.log(ex/p)),md(np.log(ex))))
    return o
if __name__=='__main__':
    J=[(tau,t,N,.8) for tau,t in ((.3,.2),(.45,.4)) for N in (5,7,9)]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(job,J)))
    for tau,t in ((.3,.2),(.45,.4)):
        for q in range(12):
            r=[R[tau,t,N,.8][q] for N in (5,7,9)]; print("tau",tau,"t",t,"b",r[2][0],"w",r[2][1],"s_b,s_w",["%.3f,%.3f"%x[2:4] for x in r],"rule:",["none" if x[4] else "shift" for x in r],"R",["%.4f"%x[5] for x in r],"| misfit rule",' '.join("%+.0e"%(x[7] if x[4] else x[6]) for x in r),"| double/single formula",' '.join("%+.0e"%x[6] for x in r),"| no shift",' '.join("%+.0e"%x[7] for x in r),flush=True)
