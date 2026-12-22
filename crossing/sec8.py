"""Hostile check of Section 8: build the full matrix P (twisted formula, zeta round a / g left / right of the axis, eta round beta / delta-1 for y in upper / lower half) and E = K_l P - 1."""
import numpy as np
from fock import *
f=F(.5,(0.,.25,.5,.75),.1); T=f.T
def cth(z,l): return sum(np.exp(l*k-np.pi*(k+z)**2/T) for k in range(-9,10))
def build(n,l,N=72,r=.1):
    M,W,B=K(f,n); K0=M.toarray(); i0,j0=n,n+.5; Kl=K0.astype(complex)
    for (i,j),k in W.items():
        for si in (1,-1):
            for sj in (1,-1):
                q=(i+si,j+sj)
                if q in B and min(i,i+si)==i0 and (2*j+sj)/2<j0: Kl[k,B[q]]*=np.exp(l*si)
    z=-f.t+n*(f.g-f.b); z0=z-round(z); ph=np.exp(2j*np.pi*(np.arange(N)+.5)/N); ang=(0.,.25,.5,.75)
    pts={'a':0+r*ph,'g':.5+r*ph,'b':.25+r*ph,'d':-.25+r*ph}; du=r*ph/N
    lE={(c,q):f.E(x,p) for c,p in pts.items() for q,x in enumerate(ang)}
    P=np.zeros((len(B),len(W)),complex); bx=list(B); wy=list(W)
    FZ={c:np.array([f.th(-f.t+pts[c]-f.d(*b))*np.prod([lE[c,q]**(-float(e)) for q,e in enumerate(f.ex(*b,n)) if e],axis=0)*du for b in bx]) for c in 'ag'}
    FW={c:np.array([f.th(f.t+pts[c]+f.d(*w))*np.prod([lE[c,q]**float(e) for q,e in enumerate(f.ex(*w,n)) if e],axis=0)*du for w in wy]) for c in 'bd'}
    S={(c,e):cth(z0+pts[e][None,:]-pts[c][:,None],l)/cth(z0,l)/f.E(pts[c][:,None],pts[e][None,:]) for c in 'ag' for e in 'bd'}
    D={k:FZ[k[0]]@S[k]@FW[k[1]].T for k in S}; sg={('a','b'):-1,('a','d'):1,('g','b'):1,('g','d'):-1}; ss={('a','b'):-1,('a','d'):1,('g','b'):-1,('g','d'):-1}; sc={('a','b'):'a',('a','d'):'a',('g','b'):'b',('g','d'):'g'}
    for i,b in enumerate(bx):
        c='a' if b[0]<=n else 'g'
        for j,w in enumerate(wy):
            e='b' if w[1]>j0 else 'd'; v=sg[c,e]*D[c,e][i,j]; ex=[q-p for p,q in zip(f.ex(*b,n),f.ex(*w,n))]
            t=sc[c,e]; p=pts[t]
            # indicator: read off from which single integral is present in the untwisted formula
            ind={('a','b'):w[0]<b[0] and w[1]<b[1],('a','d'):w[0]<b[0] and w[1]>b[1],('g','b'):w[0]>b[0] and w[1]<b[1],('g','d'):w[0]>b[0] and w[1]>b[1]}[c,e]
            if ind: v+=ss[c,e]*(f.th(f.t+p+f.d(*w))*f.th(-f.t+p-f.d(*b))*np.prod([lE[t,q]**float(x) for q,x in enumerate(ex) if x],axis=0)*du).sum()
            P[i,j]=v
    return K0,Kl,P,W,B
if __name__=='__main__':
    K0,Kl,P,W,B=build(4,0.); print("untwisted: max|K P - 1| = %.1e"%abs(K0@P-np.eye(len(W))).max())
    for l in (.3,.7,.4j):
        for n in (4,6,8,10):
            K0,Kl,P,W,B=build(n,l); E=Kl@P-np.eye(len(W)); w=np.array(list(W)); ax=w[:,0]==n; up=w[:,1]>n+.5; off=abs(E[~ax]).max(); A=E[ax][:,ax]; u=up[ax]
            same=max(abs(A[u][:,u]).max(),abs(A[~u][:,~u]).max()); X=abs(A[u][:,~u]); d=np.abs(w[ax][u][:,None,1]-w[ax][~u][None,:,1]); near=X[d<=2].max(); far=X[d>=n].max(); G=np.linalg.inv(Kl); S=np.linalg.inv(np.eye(len(W))+E); b=B[n//2*2-1 if n%4 else n-1,2*n+1]
            print("lambda",l,"n",n,"off-axis %.1e | same side %.1e (x e^{2Mn} %.2f) | across f: near %.2f far %.1e | row sum %.2f | K_l^-1 = P(1+E)^-1: %.0e"%(off,same,same*np.exp(.17329*n),near,far,abs(A).sum(1).max(),abs(G-P@S).max()/abs(G).max()),flush=True)
