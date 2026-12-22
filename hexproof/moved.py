"""Junction of the three charts moved away from the column: two (or three) candidate junctions c inside the gas facet, column y uses the farthest one."""
import numpy as np,sys
from hexinv import *
def build2(h,N,B,W,cs,l=0.,M=72,r=.1,cut=None):
    P=np.zeros((len(B),len(W)),complex); w=np.array(W); D=np.array([[abs(np.array(x)-c).max() for c in cs] for x in W]); pick=D.argmax(1)
    for m,c in enumerate(cs):
        cols=np.nonzero(pick==m)[0]
        if len(cols): P[:,cols]=chart(h,N,B,[W[k] for k in cols],np.array(c),l,M,r)
    return P
def chart(h,N,B,W,c,l=0.,M=72,r=.1):
    ph=r*np.exp(2j*np.pi*(np.arange(M)+.5)/M); du=ph/M; zh=-h.t+N/2; zh-=round(zh); d=lambda n:float(np.dot(n,AL)); P=np.zeros((len(B),len(W)),complex); eps=np.array([1e-3,0,-1e-3])
    def G(u,n):
        v=np.ones_like(u)
        for k in range(3): v=v*h.E(AL[k],u)**float(n[k])*(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u))**float(s_[k]*N)
        return v
    ci=[int(np.argmin(np.array(b)-c+eps)) for b in B]; cj=[int(np.argmax(np.array(w)-c+eps)) for w in W]
    for j in range(3):
        Q=q_[j]; H=Q+ph; cols=[k for k in range(len(W)) if cj[k]==j]
        if not cols: continue
        FW=np.array([h.th(h.t+H+d(W[k]))*G(H,W[k])*du for k in cols])
        for i in range(3):
            c0=Q+1 if i==j else p_[i]
            while c0>Q+1.01: c0-=2
            while c0<Q-1.01: c0+=2
            sg=-1 if i==j else (1 if c0>Q else -1); rows=[k for k in range(len(B)) if ci[k]==i]
            if not rows: continue
            Z=c0+ph; FZ=np.array([h.th(-h.t+Z-d(B[k]))/G(Z,B[k])*du for k in rows]); S=h.Th(zh+(H[None,:]-Z[:,None])/2,l)/h.Th(zh,l)/h.Eh(Z[:,None],H[None,:]); D=sg*(FZ@S@FW.T)
            if i!=j:
                for a,k in enumerate(rows):
                    for q,cc in enumerate(cols):
                        e=np.array(W[cc])-np.array(B[k])
                        if e[i]<0 and e[j]<0:
                            v=h.th(h.t+Z+d(W[cc]))*h.th(-h.t+Z-d(B[k]))
                            for m in range(3): v=v*h.E(AL[m],Z)**float(e[m])
                            D[a,q]+=sg*(v*du).sum()
            P[np.ix_(rows,cols)]=D
    return P
if __name__=='__main__':
    for tau in (.3,.2):
        h=Hx(tau,.1)
        for N in (4,6,8,10,12):
            B,W=region(N); K=Kmat(h,N,B,W); G=np.linalg.inv(K); m=N//3; o=[]
            for cs in ([(0,0,0)],[(m,-m,0),(-m,m,0)],[(m,-m,0),(-m,m,0),(m,0,-m),(-m,0,m),(0,m,-m),(0,-m,m)]):
                P=build2(h,N,B,W,cs); E=K@P-np.eye(len(W)); o.append(abs(E).max())
            print("tau",tau,"N",N,"max|KP-1|: junction at centre %.1e, two junctions %.1e, six junctions %.1e"%tuple(o),"| rel. error of P (max over columns) %.1e"%max(abs(P-G).max(0)/abs(G).max(0)),flush=True)
