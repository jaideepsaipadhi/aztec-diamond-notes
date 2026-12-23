"""True error matrix E = K P - 1 (double + local parts) between white vertices on the three junctions (ties of the minimum), genus 2.
Gauge-invariant size e(w,w') = sqrt|E(w,w')E(w',w)|. Expected: log e <= -(N/2)[(lam-c)(x)+(lam-c)(y)] + O(log N)."""
import sys
from szego2 import *
from levels2 import Lev
from hexinv import Hx
I3=np.eye(3,dtype=int)
def Kw(h,t,w,b):
    d=np.array(b)-np.array(w); i,j=[k for k in range(3) if d[k]==1]; A,B=(i,j) if (i,j)!=(0,2) else (2,0); return h.E(AL[A],AL[B])/(h.th(t+(np.array(w)+I3[A])@AL)*h.th(t+(np.array(w)+I3[B])@AL))
tau=float(sys.argv[1]); a=(1.5,1.5,1.); L=Lev(tau,a,nx=300,ny=48)
for t in (.1,):
    S=Sz(tau,a,t)
    for N in map(int,sys.argv[2:]):
        ws=[];gap=[]
        for ray in range(3):
            for f in (0,.25,.4,.55,.7,.85):
                m=int(round(f*N*a[ray]/2)); w=[-m]*3; w[ray]=2*m-1
                if tuple(w) in ws: continue
                x=np.array(w)/N; x-=x.mean(); cr=L.crit(x); F=L.F(x); lam=F[0][L.jc,0]; g=(lam-cr[0][0]) if len(cr)==1 else 0.; ws.append(tuple(w)); gap.append(max(g,0.))
        bs=sorted({tuple(int(v) for v in np.array(w)+I3[i]+I3[j]) for w in ws for i,j in ((0,1),(1,2),(2,0))}); ib={b:i for i,b in enumerate(bs)}; z=np.array((-t+N*S.H,-t-N*S.H)); P=S.approx(N,bs,ws,z); P2=S.approx(N,bs,ws,z,rad=.108); 
        def E(P): return np.array([[sum(Kw(S.h1,t,w,b)*P[ib[b],q] for b in [tuple(int(v) for v in np.array(w)+I3[i]+I3[j]) for i,j in ((0,1),(1,2),(2,0))]) for q in range(len(ws))] for w in ws])
        E1,E2=E(P),E(P2)
        # sign convention of the diagonal: K P = +-1
        d=np.diag(E1).real; far=[i for i in range(len(ws)) if gap[i]>.05]; s=np.sign(np.sum(d)); E1=s*E1-np.eye(len(ws)); E2=s*E2-np.eye(len(ws)); e=np.sqrt(abs(E1*E1.T)); pr=np.sqrt(abs((E1-E2)*(E1-E2).T)); g=np.array(gap); bd=np.exp(-N/2*(g[:,None]+g[None,:])); ok=pr<.2*e; r=np.where(ok,e/bd,0); print("RES tau",tau,"N",N,"junction points",len(ws),"usable pairs %d of %d"%(ok.sum(),e.size),"| max size/bound %.2f"%r.max(),"| diag errors, largest gaps:",["%.0e(g %.2f)"%(e[i,i],g[i]) for i in np.argsort(-g)[:4]],"| same/different ray max ratio %.2f"%np.sort(r.ravel())[-5],flush=True)
        idx=np.argsort(-g)[:6]; print("RES   log10 e / log10 bound among the 6 largest gaps:"," ".join("%.1f/%.1f"%(np.log10(e[i,j]+1e-30),np.log10(bd[i,j])) for q,i in enumerate(idx) for j in idx[q:]),flush=True)
