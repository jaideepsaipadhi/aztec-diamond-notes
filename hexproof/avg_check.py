"""Hostile check of Theorem M, step 4, with M CONSECUTIVE faces on the line (m,-m,0) (no large spacing). g_M(l)=log(E e^{l A_M} Th_0/Th_l) must tend to a*l (a linear function), deviation O(1/M).
Exact values from K^-1. Printed: v_M = second difference at 0 (= Var A_M - Var L); q_M = max over |l|<=1.5 real of |g_M(l) - a l - v_M l^2/2|; M v_M should stay bounded."""
import numpy as np
from hexinv import Hx,region,Kmat
def go(tau,t,N,Ms):
    h=Hx(tau,t); B,W=region(N); K=Kmat(h,N,B,W); ib={b:i for i,b in enumerate(B)}; iw={w:i for i,w in enumerate(W)}; r=max(Ms)//2; ms=[m for m in range(-r,N) if (m,-m-1,0) in iw and (m+1,-m,0) in ib]; I=[iw[m,-m-1,0] for m in ms]; J=[ib[m+1,-m,0] for m in ms]
    R=np.zeros((len(W),len(ms))); R[I,range(len(ms))]=1; G=np.linalg.solve(K,R)[J]*np.array([K[i,j] for i,j in zip(I,J)])[None,:]; z=-t+N/2; z-=round(z); Th=lambda l:sum(np.exp(-l*k-2*np.pi/tau*(k+z)**2) for k in range(-9,10)); m=np.array(ms); o=[]
    for M in Ms:
        lo=-(M//2); cnt=np.clip(m-lo+1,0,M)/M
        def g(l): return np.log(np.linalg.det(np.eye(len(m))+(np.exp(l*cnt)-1)[:,None]*G)*Th(0)/Th(l))
        e=.02; g0=g(0.); a=(g(e)-g(-e))/2/e; v=(g(e)-2*g0+g(-e))/e**2; q=max(abs(g(l)-a*l-v*l*l/2) for l in np.linspace(-1.5,1.5,13)); o.append((M,v,q))
    return o
for tau,t in ((.3,.45),(.45,.3),(.45,.1)):
    for N in (14,15): print("tau",tau,"t",t,"N",N,"| M: v_M, M v_M, q_M:",'; '.join("%d: %.2e %.3f %.1e"%(M,v,M*v,q) for M,v,q in go(tau,t,N,(1,2,3,5,7,9))),flush=True)
