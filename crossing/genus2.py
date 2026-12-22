"""Genus-2 test. M-curve = double of the upper half plane minus two discs (real Schottky group, gamma_j(z)=c_j+r_j^2/(z-conj c_j)). Fock weights with this curve.
PREDICTION: the vector discrete Gaussian P(k) ~ exp(-pi (k+z)^T Y^{-1} (k+z)), Y=Im B, z=-t+n(A(g)-A(beta)), becomes z + A(s_w) - A(s_b)."""
import numpy as np,itertools,json,sys
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,ctx
import fock
class F2:
    def __init__(s,c,r,ang,t,L=5):
        s.c,s.r=c,r; s.t=np.array(t); s.ang=ang; G=[np.array([[cj,rj*rj-abs(cj)**2],[1,-np.conj(cj)]]) for cj,rj in zip(c,r)]; G=[m/np.sqrt(np.linalg.det(m)+0j) for m in G]; gen=[(j,e) for j in (0,1) for e in (1,-1)]
        mat=lambda q: G[q[0]] if q[1]>0 else np.linalg.inv(G[q[0]])
        W=[((),np.eye(2,dtype=complex))]; lay=W[:]
        for _ in range(L): lay=[(w+(q,),m@mat(q)) for w,m in lay for q in gen if not(w and w[-1]==(q[0],-q[1]))]; W+=lay
        half=[]; seen=set()
        for w,m in W[1:]:
            inv=tuple((j,-e) for j,e in reversed(w))
            if inv not in seen: seen.add(w); half.append(m)
        s.half=np.array(half); s.fix=[]
        for m in G:
            q=np.roots([m[1,0],m[1,1]-m[0,0],-m[0,1]]); q=q[np.argsort(q.imag)]; s.fix.append(q)    # lower, upper
        s.cos=[[(m[0,0]*s.fix[j]+m[0,1])/(m[1,0]*s.fix[j]+m[1,1]) for w,m in W if not(w and w[-1][0]==j)] for j in (0,1)]; s.cos=[np.array(q) for q in s.cos]
        s.a,s.b,s.g,s.b2=ang; s.Aab=[s.A(x) for x in ang]
        # periods: B_ij = int over b_j = A_i(gamma_j z)-A_i(z)
        z0=.37+.2j; B=np.zeros((2,2),complex)
        for j in (0,1):
            m=G[j]; z1=(m[0,0]*z0+m[0,1])/(m[1,0]*z0+m[1,1])
            for i in (0,1): B[i,j]=np.sum(np.log((z1-s.cos[i][:,1])/(z1-s.cos[i][:,0])*(z0-s.cos[i][:,0])/(z0-s.cos[i][:,1])))/(2j*np.pi)
        s.Bfull=B; s.Y=np.abs(B.imag); s.Y=(np.sign(B.imag)*np.sign(B.imag[0,0]))*s.Y; k=np.array(list(itertools.product(range(-9,10),repeat=2))); s.k=k; s.w=np.exp(-np.pi*np.einsum('ai,ij,aj->a',k,s.Y,k))
    def A(s,x): return np.array([np.sum(np.angle((x-q[:,1])/(x-q[:,0])))/(2*np.pi) for q in s.cos])   # mod Z^2, real x
    def E(s,x,y):
        x,y=np.asarray(x,complex),np.asarray(y,complex); p=y-x
        for m in s.half:
            gx=(m[0,0]*x+m[0,1])/(m[1,0]*x+m[1,1]); gy=(m[0,0]*y+m[0,1])/(m[1,0]*y+m[1,1]); p=p*(x-gy)*(y-gx)/((x-gx)*(y-gy))
        return p
    def Er(s,x,y): return float(s.E(x,y).real)
    def th(s,v): return float((s.w*np.cos(2*np.pi*s.k@np.asarray(v))).sum())
    def ex(s,i,j,n): return ((i+1)//2,(j+1)//2-(n+1),n-i//2,-(j//2))
    def d(s,i,j): e=s.ex(i,j,0); return sum(e[q]*s.Aab[q] for q in range(4))
    def lam(s,m,u): return sum(q*np.log(np.abs(s.E(x,u))) for q,x in zip(m,s.ang) if q)
PAR=dict(c=(-.75+1.0j,.9+1.15j),r=(.42,.5),ang=(-1.9,-.25,.55,2.6),t=(.1,.27))
class Kf:   # adapter for fock.K
    def __init__(s,f): s.f=f; s.c={}; s.a,s.b,s.g,s.b2=f.ang; s.t=f.t
    def E(s,x,y):
        if (x,y) not in s.c: s.c[x,y]=s.f.Er(x,y)
        return s.c[x,y]
    def th(s,v): return s.f.th(v)
    def d(s,i,j): return s.f.d(i,j)
arc=lambda lo,hi,N=6001: np.tan(np.linspace(np.arctan(lo),np.arctan(hi)+(np.pi if hi<lo else 0),N)[1:-1])
def crit(f,p,r):
    u=arc(f.a,f.g); sb=u[f.lam((p,0,1-p,-1),u).argmax()]; v=arc(f.b2,f.b); sw=v[f.lam((0,-r,1,-(1-r)),v).argmin()]; return sb,sw
def order(f,x): return (np.arctan(x)-np.arctan(f.b2))%np.pi     # position on A0 starting at delta
def facets(f,N=33):
    o=[[],[]]
    for j in (0,1):
        u=f.c[j]+f.r[j]*np.exp(2j*np.pi*np.arange(400)/400); L=[np.log(np.abs(f.E(x,u))) for x in f.ang]
        for X in np.linspace(.03,.97,N):
            for Y in np.linspace(.03,.97,N):
                q=X*L[0]-Y*L[1]+(1-X)*L[2]-(1-Y)*L[3]; d=np.sign(np.r_[q[1:],q[0]]-q)
                if (d!=np.roll(d,1)).sum()==4: o[j].append((X,Y))
    return o
if __name__=='__main__':
    f=F2(**PAR); print("B",np.round(f.Bfull,5).tolist()); print("angles: E>0",f.Er(f.a,f.b)>0,f.Er(f.b,f.g)>0,f.Er(f.g,f.b2)>0)
    # quasi-periodicity and Fay checks
    rng=np.random.default_rng(0); S=lambda z,x,y: f.th(z+f.A(y)-f.A(x))/(f.th(z)*f.Er(x,y)); er=0
    for _ in range(20):
        z=rng.random(2); x,y,sb,sw=rng.uniform(-3,3,4); l=S(z,x,y)-S(z,x,sw)*S(z,sb,y)/S(z,sb,sw); q=S(z+f.A(sw)-f.A(sb),x,y)*f.Er(x,sb)/f.Er(x,sw)*f.Er(y,sw)/f.Er(y,sb); er=max(er,abs(l-q)/(abs(l)+abs(q)))
    print("Fay identity genus 2, max rel err %.1e"%er)
    M,W,B=fock.K(Kf(f),3); I=np.linalg.inv(M.toarray()); print("n=3 matrix ok, cond %.1e"%np.linalg.cond(M.toarray()))
    for j,o in enumerate(facets(f)): o=np.array(o); print("facet",j,"grid points",len(o),"centre",o.mean(0) if len(o) else None, "extent",(o.min(0),o.max(0)) if len(o) else None)
    for p,r in ((1/8,1/8),(1/2,1/2),(3/8,5/8),(5/8,5/8),(3/4,1/2)): sb,sw=crit(f,p,r); print("p,r",p,r,"s_b %.4f s_w %.4f"%(sb,sw),"crossed" if order(f,sb)<order(f,sw) else "uncrossed","shift",np.round((f.A(sw)-f.A(sb)+.5)%1-.5,4))
