"""Hexagon with one black and one white boundary vertex removed. Exact: R(l) = [E' e^{l h}]/[E e^{l h}] = K_l^{-1}(b,w)/K^{-1}(b,w) (from determinants/solves).
Theory, no free parameter: P_l(b,w)/P_0(b,w) (double integral with Th_l(z+(eta-zeta)/2)/Th_l(z)), up to e^{l*integer}.  Limit law: Th_l(z+(s_w-s_b)/2)/Th_0(..) * Th_0(z)/Th_l(z)."""
import sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
from hp_hex import *
from twist import edges_cut
def saddles(tau,N,b,w):    # critical points on the outer oval (length 2) of the actions of b, w: exponents n_k + s_k N at alpha_k, n_k - s_k N at alpha_k+1
    from hexinv import Hx,AL,s_
    h=Hx(tau,0.); f=lambda n,u: sum((n[k]+s_[k]*N)*np.log(abs(h.Eh(AL[k],u))) for k in range(3) if n[k]+s_[k]*N)+sum((n[k]-s_[k]*N)*np.log(abs(h.Eh(AL[k]+1,u))) for k in range(3) if n[k]-s_[k]*N)
    return f
def job(a):
    tau,t,N,l=a; ctx.prec=420; h=HP(tau,t); B,W=region(N); K=kmat(h,N,B,W); f=arb(l).exp(); Kl=acb_mat(K)
    for i,j in edges_cut(W,B): Kl[i,j]=Kl[i,j]*f
    m=N//3; 
    # black vertices on the side n_1=N, white vertices on the sides n_2=-N, n_3=-N (adjacent) and n_1=-N (opposite)
    bs=[(N,-m,1-N+m),(N,-N+1+m,-m)]; ws=[(m-1,-N,N-m),(N-1-m,-N,m),(N-1-m,m,-N),(-N,N-1-m,m)]
    ib={b:i for i,b in enumerate(B)}; iw={w:i for i,w in enumerate(W)}; R=acb_mat([[int(k==iw[w]) for w in ws] for k in range(len(W))]); X0=K.solve(R); X1=Kl.solve(R); o=[]
    for b in bs:
        for q,w in enumerate(ws):
            ex=(X1[ib[b],q]/X0[ib[b],q]).real; p=(approx(h,N,[b],[w],[(0,0,0)],-l)[0,0]/approx(h,N,[b],[w],[(0,0,0)],0)[0,0]).real; g=float((ex/p).log()); k=round(g/l); o.append((b,w,float(ex),k,g-k*l))
    return o
if __name__=='__main__':
    J=[(tau,.1,N,.5) for tau in (.3,.45) for N in (3,5,7,9)]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(job,J)))
    for tau in (.3,.45):
        for q in range(8):
            rows=[R[j][q] for j in J if j[0]==tau]; print("tau",tau,"b,w at N=9:",rows[-1][0],rows[-1][1],"| exact R:",' '.join('%.3f'%r[2] for r in rows),"| log(exact/theory) mod l, N=3,5,7,9:",' '.join('%+.1e'%r[4] for r in rows),flush=True)
