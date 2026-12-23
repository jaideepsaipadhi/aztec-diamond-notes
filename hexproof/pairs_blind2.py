"""PRE-REGISTERED (second version; the first, pairs_blind.py, FAILED). Reason claimed: approx() chooses the lift of the zeta circle p_i in (Q-1,Q+1] separately for each eta chart Q=q_j; a determinant needs one fixed lift of each p_i for all columns,
since S_l(zeta+2,eta) = e^{l} S_l (up to the sign of Eh, already in the l=0 formula). Correction, no freedom: multiply entry (b,w) of P_l by exp(l*(p_i - c0)/2), p=(7,3,11)/6 fixed.
Claim: |log misfit| of det P_l/det P_0 falls from N=5 to 9 in every case and is < 2e-2 at N=9, for the old parameters and for the new ones (t=.3,.15; l=-1.1; and configuration C with whites on three different sides... two of them)."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from hp_hex import *
from twist import edges_cut
from pairs_blind import conf
def conf2(N): 
    o=conf(N); m=(N-1)//2; o["C"]=([(N,-m,1-N+m),(1-N+m,-m,N)],[(m,N-1-m,-N),(-N,m,N-1-m)]); return o
eps=(1e-3,0,-1e-3); p6=(7,3,11); q6=(1,9,5)
def lift(b,w):
    i=int(np.argmin([b[k]+eps[k] for k in range(3)])); j=int(np.argmax([w[k]+eps[k] for k in range(3)])); Q=q6[j]; c0=Q+6 if i==j else p6[i]
    while c0>Q+6: c0-=12
    while c0<Q-6: c0+=12
    d=(p6[i]-c0); assert d%12==0; return d//12
def job(a):
    tau,t,N,l=a; ctx.prec=420; h=HP(tau,t); B,W=region(N); K=kmat(h,N,B,W); f=arb(l).exp(); Kl=acb_mat(K)
    for i,j in edges_cut(W,B): Kl[i,j]=Kl[i,j]*f
    o={}; dt=lambda M:(M[0,0]*M[1,1]-M[0,1]*M[1,0]); md=lambda g:g-l*round(g/l)
    for c,(bs,ws) in conf2(N).items():
        ib=[B.index(b) for b in bs]; R=acb_mat([[int(W[k]==w) for w in ws] for k in range(len(W))]); X0=K.solve(R); X1=Kl.solve(R); s=lambda X:dt(acb_mat([[X[i,q] for q in range(2)] for i in ib])); ex=float((s(X1)/s(X0)).real)
        P1=approx(h,N,bs,ws,[(0,0,0)],-l); P1=acb_mat([[P1[i,j]*(arb(-l)*lift(bs[i],ws[j])).exp() for j in range(2)] for i in range(2)]); p=float((dt(P1)/dt(approx(h,N,bs,ws,[(0,0,0)],0))).real); o[c]=(ex,md(np.log(ex/p)) if ex/p>0 else 9.,md(np.log(ex)))
    return o
if __name__=='__main__':
    P=((.3,.2,.8),(.3,.45,.8),(.45,.4,.8),(.45,.1,.8),(.45,.3,-1.1),(.3,.15,-1.1)); J=[(tau,t,N,l) for tau,t,l in P for N in (5,7,9)]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(job,J)))
    for tau,t,l in P:
        for c in "ABC": r=[R[tau,t,N,l][c] for N in (5,7,9)]; print("tau",tau,"t",t,"l",l,"config",c,"R",' '.join("%.4f"%x[0] for x in r),"| log misfit, formula",' '.join("%+.0e"%x[1] for x in r),"| no shift",' '.join("%+.0e"%x[2] for x in r))
