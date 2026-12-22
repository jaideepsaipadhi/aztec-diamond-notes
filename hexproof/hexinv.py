"""Approximate inverse for the regular hexagon, Kuijlaars-type weights (one angle per family, angles 1/6,1/2,5/6; parameters tau,t).
Honeycomb: faces n in Z^3 with sum 0, black sum +1, white sum -1; black b = w+e_i+e_j. Hexagon of side N: black -N+1<=n_i<=N, white -N<=n_i<=N-1.
Double cover: coordinate u mod 2. Exponents of the kernel at alpha_k: n_k+s_k N, at alpha_k+1: n_k-s_k N, s=(-,+,-).
Three charts for zeta (circle round the pole p_i, i=argmin n(x)), three for eta (circle round q_j, j=argmax n(y))."""
import numpy as np,itertools,sys
AL=np.array([1/6,1/2,5/6]); s_=np.array([-1,1,-1])
class Hx:
    def __init__(s,tau,t): s.tau,s.t=tau,t; s.q=np.exp(-np.pi*tau); s.qh=np.exp(-np.pi*tau/2); s.d1=s._t1(1e-6,s.q)/1e-6; s.d1h=s._t1(1e-6,s.qh)/1e-6
    @staticmethod
    def _t1(u,q): return sum((-1)**k*2*q**((k+.5)**2)*np.sin((2*k+1)*np.pi*u) for k in range(14))
    def E(s,x,u): return s._t1(u-x,s.q)/s.d1                 # base prime form
    def Eh(s,x,u): return 2*s._t1((u-x)/2,s.qh)/s.d1h         # prime form of the double cover, ~ u-x
    def th(s,v): return 1+sum(2*s.q**(k*k)*np.cos(2*np.pi*k*v) for k in range(1,14))
    def Th(s,v,l=0.): return sum(np.exp(l*k-2*np.pi*(k+v)**2/s.tau) for k in range(-9,10))
def region(N):
    R=range(-N,N+1); B=[(a,b,1-a-b) for a in R for b in R if all(-N+1<=x<=N for x in (a,b,1-a-b))]; W=[(a,b,-1-a-b) for a in R for b in R if all(-N<=x<=N-1 for x in (a,b,-1-a-b))]; return B,W
def Kmat(h,N,B,W):
    ib={b:i for i,b in enumerate(B)}; K=np.zeros((len(W),len(B))); d=lambda n:float(np.dot(n,AL))
    for r,w in enumerate(W):
        for i,j in ((0,1),(1,2),(2,0)):
            b=list(w); b[i]+=1; b[j]+=1; b=tuple(b)
            if b in ib: f=list(w); f[i]+=1; g=list(w); g[j]+=1; K[r,ib[b]]=h.E(AL[i],AL[j])/(h.th(h.t+d(f))*h.th(h.t+d(g)))
    return K
p_=np.array([AL[0]+1,AL[1],AL[2]+1]); q_=np.array([AL[0],AL[1]+1,AL[2]])     # poles in zeta (index = side n_i=-N), in eta (side n_j=N)
def build(h,N,B,W,M=64,r=.1,zh=None):
    ph=r*np.exp(2j*np.pi*(np.arange(M)+.5)/M); du=ph/M; zh=-h.t+N/2 if zh is None else zh; zh-=round(zh); d=lambda n:float(np.dot(n,AL))
    def G(u,n):      # product of prime forms with the exponents of n
        v=np.ones_like(u)
        for k in range(3): v=v*h.E(AL[k],u)**float(n[k])*(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u))**float(s_[k]*N)
        return v
    P=np.zeros((len(B),len(W)),complex); ci=[int(np.argmin(b)) for b in B]; cj=[int(np.argmax(w)) for w in W]
    for j in range(3):
        Q=q_[j]; H=Q+ph; cols=[c for c in range(len(W)) if cj[c]==j]; FW=np.array([h.th(h.t+H+d(W[c]))*G(H,W[c])*du for c in cols])
        for i in range(3):
            if i==j: c0=Q+1; sg=-1
            else:
                c0=p_[i]
                while c0>Q+1: c0-=2
                while c0<Q-1: c0+=2
                sg=1 if c0>Q else -1
            rows=[k for k in range(len(B)) if ci[k]==i]; Z=c0+ph; FZ=np.array([h.th(-h.t+Z-d(B[k]))/G(Z,B[k])*du for k in rows])
            S=h.Th(zh+(H[None,:]-Z[:,None])/2)/h.Th(zh)/h.Eh(Z[:,None],H[None,:]); D=sg*(FZ@S@FW.T)
            if i!=j:
                for a,k in enumerate(rows):
                    for c,cc in enumerate(cols):
                        e=np.array(W[cc])-np.array(B[k])
                        if e[i]<0 and e[j]<0:
                            v=h.th(h.t+Z+d(W[cc]))*h.th(-h.t+Z-d(B[k]))
                            for m in range(3): v=v*h.E(AL[m],Z)**float(e[m])
                            D[a,c]+=sg*(v*du).sum()
            P[np.ix_(rows,cols)]=D
    return P
if __name__=='__main__':
    for tau,t in ((.5,.1),(.3,.1)):
        h=Hx(tau,t)
        for N in (2,3,4,6,8):
            B,W=region(N); K=Kmat(h,N,B,W); P=build(h,N,B,W); E=K@P-np.eye(len(W)); G=np.linalg.inv(K); row=abs(E).max(1); w=np.array(W)
            clean=np.array([len({int(np.argmin(np.array(x)+np.eye(3)[a]+np.eye(3)[b])) for a,b in ((0,1),(1,2),(2,0))})==1 for x in W])   # all three neighbours in one chart
            print("tau",tau,"N",N,"size",len(W),"| K P-1: inside charts %.1e, across chart boundaries %.1e"%(row[clean].max() if clean.any() else 0,row[~clean].max()),"| max|P-K^-1|/max|K^-1| %.1e"%(abs(P-G).max()/abs(G).max()),flush=True)
