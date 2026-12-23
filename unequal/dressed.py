"""One-gas chart inverse for the hexagon with half-widths a, with the kernel S or the kernel dressed on the loop gamma:
 S*(ze,et) = S(ze,et) - sum_{ab} S(ze,u_a+1) mu_a [(1+M)^-1]_{ab} S(u_b,et),  M_{ba} = S(u_b,u_a+1) mu_a,  mu = sigma G(u) du/(2 pi i)."""
import sys; sys.path.insert(0,'../hexproof')
import numpy as np
from hexinv import Hx,AL,p_,q_,s_
from pinch import crit
def region(a):
    R=range(-max(a),max(a)+1); ok=lambda n,lo,hi:all(-a[k]+lo<=n[k]<=a[k]+hi for k in range(3))
    return [b for x in R for y in R if ok(b:=(x,y,1-x-y),1,0)],[w for x in R for y in R if ok(w:=(x,y,-1-x-y),0,-1)]
def Kmat(h,B,W):
    ib={b:i for i,b in enumerate(B)}; K=np.zeros((len(W),len(B))); d=lambda n:float(np.dot(n,AL))
    for r,w in enumerate(W):
        for i,j in ((0,1),(1,2),(2,0)):
            b=list(w); b[i]+=1; b[j]+=1; b=tuple(b)
            if b in ib: f=list(w); f[i]+=1; g=list(w); g[j]+=1; K[r,ib[b]]=h.E(AL[i],AL[j])/(h.th(h.t+d(f))*h.th(h.t+d(g)))
    return K
def build(h,a,B,W,sigma=0,shift=0.,M=64,r=.1,n=160,anc=(0,0,0),ci=None,cj=None):
    ph=r*np.exp(2j*np.pi*(np.arange(M)+.5)/M); du=ph/M; zh=-h.t+.5*sum((p_[k]-q_[k])*a[k] for k in range(3)); d=lambda m:float(np.dot(m,AL)); zh-=round(zh)
    def G(u,m):
        v=np.ones_like(u)
        for k in range(3): v=v*h.E(AL[k],u)**float(m[k])*(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u))**float(s_[k]*a[k])
        return v
    S0=lambda Z,H:h.Th(zh+(H[None,:]-Z[:,None])/2)/h.Th(zh)/h.Eh(Z[:,None],H[None,:])
    if sigma:
        th=crit(a,h.tau)[0]+shift; u=th+1j*h.tau*(np.arange(n)+.5)/n; mu=sigma*G(u+1,(0,0,0))/G(u,(0,0,0))*h.tau/(2*np.pi*n); X=np.linalg.inv(np.eye(n)+S0(u,u+1)*mu[None,:]); S=lambda Z,H:S0(Z,H)-(S0(Z,u+1)*mu[None,:])@X@S0(u,H); build.D=1/np.linalg.det(X)
    else: S=S0
    P=np.zeros((len(B),len(W)),complex); ci=ci or [int(np.argmin(np.array(b)-anc)) for b in B]; cj=cj or [int(np.argmax(np.array(w)-anc)) for w in W]
    for j in range(3):
        Q=q_[j]; H=Q+ph; cols=[c for c in range(len(W)) if cj[c]==j]; FW=np.array([h.th(h.t+H+d(W[c]))*G(H,W[c])*du for c in cols])
        for i in range(3):
            if i==j: c0=Q+1; sg=-1
            else:
                c0=p_[i]
                while c0>Q+1: c0-=2
                while c0<Q-1: c0+=2
                sg=1 if c0>Q else -1
            rows=[k for k in range(len(B)) if ci[k]==i]; Z=c0+ph
            if not rows or not cols: continue
            FZ=np.array([h.th(-h.t+Z-d(B[k]))/G(Z,B[k])*du for k in rows])
            D=sg*(FZ@S(Z,H)@FW.T)
            if i!=j:
                for x,k in enumerate(rows):
                    for c,cc in enumerate(cols):
                        e=np.array(W[cc])-np.array(B[k])
                        if e[i]<0 and e[j]<0:
                            v=h.th(h.t+Z+d(W[cc]))*h.th(-h.t+Z-d(B[k]))
                            for m in range(3): v=v*h.E(AL[m],Z)**float(e[m])
                            D[x,c]+=sg*(v*du).sum()
            P[np.ix_(rows,cols)]=D
    return P
if __name__=="__main__":
    for tau,a in ((.3,(5,5,4)),(.3,(6,6,4)),(.3,(7,7,4)),(.3,(7,7,3))):
        h=Hx(tau,.23); B,W=region(a); K=Kmat(h,B,W); g=np.linalg.inv(K); th=crit(a,tau); c=[i for i,b in enumerate(B) if max(map(abs,b))<=2]; cw=[i for i,w in enumerate(W) if max(map(abs,w))<=2]
        print("tau",tau,"a",a,"size",len(B),"th %.3f F(th) %.2f"%(th[0],th[1]))
        for sg,sh in ((0,0),(1,.12),(1,-.12),(-1,.12),(-1,-.12)):
            P=build(h,a,B,W,sg,sh); E=K@P-np.eye(len(W)); ray=[int(np.argmin(w)) for w in W]; mn=[sorted(w) for w in W]
            print("   sigma",sg,"shift",sh,"D",np.round(build.D,4) if sg else "", "| max|P-g|/max|g| all %.1e centre %.1e"%(abs(P-g).max()/abs(g).max(),abs(P-g)[np.ix_(c,cw)].max()/abs(g[np.ix_(c,cw)]).max()),"| rows of E within centre: %.1e"%abs(E[np.ix_(cw,cw)]).max(),flush=True)
