"""Local statistics in the liquid region (Theorem V): P(edge w-b) -> value of the ergodic Gibbs measure with parameter c(x), c = critical point on the double cover, reduced mod 1 to the base curve:
 prob = sg*[ (arg E(al_i,c)-arg E(al_j,c))/pi + (L_tau(t+d(w+e_i))-L_tau(t+d(w+e_j))) Im c/pi ] mod 1, b=w+e_i+e_j; one global pair of signs (4 choices) fixed at the first face; error expected O(N^{-1/2})."""
import sys; sys.argv=['x']
import numpy as np
from hexsurf import *
def La(tau,v): k=np.arange(1,14); g=np.exp(-np.pi*tau*k*k); return -4*np.pi*(k*g*np.sin(2*np.pi*k*v)).sum()/(1+2*(g*np.cos(2*np.pi*k*v)).sum())
best=None
for tau,t in ((.9,.2),(.7,.35)):
    for N in (8,12,16,20):
        h=Hx(tau,t); B,W=region(N); from hexinv import Kmat
        K=Kmat(h,N,B,W); G=np.linalg.inv(K); ib={b:k for k,b in enumerate(B)}; PR=G.T*K; d=lambda n:float(np.dot(n,AL)); E=[]; 
        for r,w in enumerate(W):
            x=np.array(w)/N; k,c=('',None) if max(abs(x))>.85 or (w[0]*7+w[1]*3)%(1 if N<14 else 3) else crit(h,N,tuple(y+1/3 for y in w))
            if k!='liquid' or not .15<c.imag/(tau/2)<.85: continue
            for i,j in ((0,1),(1,2),(2,0)):
                b=list(w); b[i]+=1; b[j]+=1; b=tuple(b); f1=list(w); f1[i]+=1; f2=list(w); f2[j]+=1
                A=(np.angle(h.E(AL[i],c))-np.angle(h.E(AL[j],c)))/np.pi; Bt=(La(tau,t+d(f1))-La(tau,t+d(f2)))*c.imag/np.pi; E.append((PR[r,ib[b]],A,Bt))
        E=np.array(E)
        if best is None: best=min(((s1,s2) for s1 in (1,-1) for s2 in (1,-1)),key=lambda s:np.abs(md(E[:,0]-s[0]*E[:,1]-s[1]*E[:,2])).mean()); print("RES signs",best)
        e=md(E[:,0]-best[0]*E[:,1]-best[1]*E[:,2]); s0=md(E[:,0]-best[0]*E[:,1]); print("RES tau",tau,"N",N,"edges",len(e),"row sums-1 %.0e"%abs(PR.sum(1)-1).max(),"rms error %.4f rms*sqrt N %.3f mean %.4f"%(np.sqrt((e**2).mean()),np.sqrt((e**2).mean()*N),e.mean()),"| without the theta term rms %.4f"%np.sqrt((s0**2).mean()),flush=True)
