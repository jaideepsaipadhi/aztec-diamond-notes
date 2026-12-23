"""Twisted matrix K_l: weights e^{+-l_j} on a cut from the gas centre f_j outwards along (1,-1,0). Compare G_l(b,w)/G(b,w) (exact) with P_l/P,
P_l = double contour formula (small circles) with kernel Th_{S,l}(z+D)/Th_{S,l}(z). A factor e^{l.integer} (gauge: side of the cut, routing round the ovals) is allowed and printed."""
from szego2 import *
import copy
class Sl(Sz):
    lv=np.zeros(2)
    def th(s,v,odd=False):
        d=np.array([.5,0.]) if odd else np.zeros(2); m=s.k[:,:,None]+d[None,:,None]+v.reshape(2,-1)[None]; e=np.exp(-.5*np.einsum('nia,ij,nja->na',m,s.Q,m))
        e=e*((-1.)**s.k[:,0])[:,None] if odd else e*np.exp(s.k@s.lv)[:,None]
        return e.sum(0).reshape(v.shape[1:])
def twisted(X,cuts):   # cuts: list of (face,dir,l)
    Y=copy.copy(X); Y.v=X.v.copy(); pos={(int(r),int(c)):i for i,(r,c) in enumerate(zip(X.r,X.c))}
    for f,sg,l in cuts:
        for j in (range(0,400) if sg>0 else range(-1,-400,-1)):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: Y.v[pos[X.iw[w],X.ib[b]]]*=np.exp(sg*l)
    return Y
if __name__=='__main__':
    tau=.4;a=(1.5,1.5,1.);t=.1; S=Sl(tau,a,t); pts={'A':(-.35,-.4,.75),'B':(.1,-.55,.45),'C':(-.2,.6,-.4),'D':(.45,.25,-.7),'E':(-.5,.2,.3)}
    for N in map(int,sys.argv[1:]):
        A=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A); m=int(round(1.2*N)); m-=m%3; f1,f2=(-m,m,0),(m,-m,0); F={k:np.round(N*np.array(v)).astype(int) for k,v in pts.items()}
        for f in F.values(): f[2]=-f[0]-f[1]
        W=[tuple(int(v) for v in f+np.array([0,-1,0])) for f in F.values()]; B=[tuple(int(v) for v in f+np.array([1,0,0])) for f in F.values()]; rq=[(b,j) for b in B for j in range(len(W))]; sh=(len(B),len(W)); G=X.solve(W,rq).reshape(sh); z=np.array([-t+N*S.H,-t-N*S.H]); S.lv=np.zeros(2); P=S.approx(N,B,W,z); PP=S.approx(N,B,W,z,rad=.107)
        for l in ((.7,0.),(0.,.7),(.5,-.9)):
            Gl=twisted(X,[(f1,-1,l[0]),(f2,1,l[1])]).solve(W,rq).reshape(sh); best=None
            for sw in (0,1):
                for sg in (1,-1):
                    S.lv=sg*np.array(l[::-1] if sw else l); zr=z-np.round(z); Pl=S.approx(N,B,W,z); R=(Gl/G)/(Pl/P).real; M={}
                    lat=[(np.exp(l[0]*i+l[1]*j),(i,j)) for i in range(-2,3) for j in range(-2,3)]; e=np.array([[min((abs(R[p,q]/g-1),ij) for g,ij in lat) for q in range(sh[1])] for p in range(sh[0])],dtype=object); er=np.array([[e[p,q][0] for q in range(sh[1])] for p in range(sh[0])],float); bad=np.sqrt(abs((P-G)*(P-G).T))/np.sqrt(np.outer(np.diag(abs(G)),np.diag(abs(G)))); med=np.median(er)
                    if best is None or med<best[0]: best=(med,sw,sg,er,[[e[p,q][1] for q in range(sh[1])] for p in range(sh[0])],abs(Gl/G-1))
            print("RES N",N,"l",l,"swap",best[1],"sign",best[2],"| median |ratio-1| %.1e, untwisted would give %.1e"%(best[0],np.median(best[5])),"| per pair:"," ".join("%s%s %.0e%s"%(k1,k2,best[3][p][q],best[4][p][q] if best[4][p][q]!=(0,0) else '') for p,k1 in enumerate(pts) for q,k2 in enumerate(pts)),flush=True)
