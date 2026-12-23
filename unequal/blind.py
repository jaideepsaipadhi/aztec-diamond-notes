"""Registered test of README.md."""
import sys,numpy as np
sys.path.insert(0,'../hexproof'); TAU=float(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1][:1] in '0.1' else 0
from hexinv import Hx,AL
p=np.array([7/6,1/2,11/6]); q=np.array([1/6,3/2,5/6])
def logdet(h,A,B,ls):
    R=range(-max(A)-1,max(B)+2); W=[(a,b,-1-a-b) for a in R for b in R if all(-A[k]<=v<=B[k]-1 for k,v in enumerate((a,b,-1-a-b)))]; Bl=[(a,b,1-a-b) for a in R for b in R if all(-A[k]+1<=v<=B[k] for k,v in enumerate((a,b,1-a-b)))]
    assert len(W)==len(Bl),(len(W),len(Bl)); ib={b:i for i,b in enumerate(Bl)}; K=np.zeros((len(W),len(W)),complex); cut=[]; d=lambda n:float(np.dot(n,AL))
    for r,w in enumerate(W):
        for i,j in ((0,1),(1,2),(2,0)):
            b=list(w); b[i]+=1; b[j]+=1; b=tuple(b)
            if b in ib:
                f=list(w); f[i]+=1; g=list(w); g[j]+=1; K[r,ib[b]]=h.E(AL[i],AL[j])/(h.th(h.t+d(f))*h.th(h.t+d(g)))
                if (i,j)==(0,1) and w[2]==0 and w[0]>=0: cut.append((r,ib[b]))
    G=np.linalg.inv(K); o=[]
    for l in ls:   # det(1 + (e^l-1) K_cut G) restricted to the cut
        n=len(cut); T=np.array([[K[r,c]*G[c,r2]*(np.exp(l)-1) for r2,_ in cut] for r,c in cut]); o.append(np.linalg.det(np.eye(n)+T))
    return np.array(o)
LS=np.array([.5,1.,1.5j])
PERT=[((1,0,0),(0,1,0)),((0,1,0),(0,0,1)),((1,0,0),(1,0,0)),((1,1,0),(0,1,1)),((0,0,1),(0,1,0)),((1,0,1),(0,2,0))]
def zz(t,A,B): return -t+.5*(np.dot(p,A)-np.dot(q,B))
def pred(h,z,sg): return np.array([h.Th(z,sg*l)/h.Th(z) for l in LS])
if __name__=='__main__':
    res=[]
    for tau in (.3,.45):
        for t in (.1,.27):
            h=Hx(tau,t)
            for N in (8,11):
                A0=(N,)*3; E0=logdet(h,A0,A0,LS)
                for dA,dB in PERT:
                    A=tuple(N+x for x in dA); B=tuple(N+x for x in dB); E=logdet(h,A,B,LS); r=E/E0; z=zz(t,A,B); z0=zz(t,A0,A0)
                    red=lambda v:v-round(v); e={}
                    for sg in (1,-1):
                        P=pred(h,red(z),sg)/pred(h,red(z0),sg); e[sg]=min((abs(r/(P*np.exp(m*LS))-1).max(),m) for m in range(-40,41))
                    P=np.ones(3); e0=min((abs(r/(np.exp(m*LS))-1).max(),m) for m in range(-40,41)); res.append((tau,t,N,dA,dB,z-z0,e,e0))
    S=min((1,-1),key=lambda s:sum(np.log(x[6][s][0]) for x in res)); print("RES global sign",S)
    for tau,t,N,dA,dB,dz,e,e0 in res:
        A=np.array(dA);B=np.array(dB); sd=tuple(int(A[(k+1)%3]+A[(k+2)%3]-B[k]) for k in range(3)); print("RES tau %.2f t %.2f N %2d sides N+%s shift %+.4f | error %.1e (m=%d) | other sign %.1e | no shift %.1e"%(tau,t,N,sd,dz,*e[S],e[-S][0],e0[0]))
