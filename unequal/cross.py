"""Shapes where (J0) fails: can the interface cross the gas region where the extra term is harmless?
Graph: cells {lam>c} of the liquid region = components on S_+ in the u-plane (j0scan.py); the gas region of O_j as a raster in the x-plane, linked to the components through x(th), th in O_j.
Success = the component at the tip is joined to one that reaches the outer arctic curve.
 A no gas; B gas allowed where lam > max_O F; D gas allowed where lam>c+ (control: must succeed); C for a given gas point x: gas allowed where t(x,x')=c-(x)-lam(x')-d(x,x') < 0 and lam(x')>c+(x')."""
import numpy as np,sys
from scipy.ndimage import label
import j0scan as J
from branchmap import BM,AL
src=open('j0scan.py').read(); body=src[src.index('def comps'):src.index("if __name__=='__main__'")]; i=body.index('    return out,other'); body=body[:i]+"    return lab,near,x1[-1],x2[-1],F[-1],l[0][-1]-l[2][-1],l[1][-1]-l[2][-1]\n"
ns={}; exec("import numpy as np,collections\nimport scipy.sparse as sp\nfrom scipy.sparse.csgraph import connected_components as cc\nfrom branchmap import AL\n"+body,ns)
def work(s,c0,n=121,nsamp=40):
    r=ns['comps'](s,c0,nx=360,ny=80)
    if r is None: return None
    lab,near,x1,x2,F0,h1,h2=r; outer=set(np.unique(lab[:,0]))-{-1}; ga=[]
    for j,sg in ((0,1),(1,-1)):
        px,py=sg*x1,sg*x2; X,Y=np.meshgrid(np.linspace(px.min(),px.max(),n),np.linspace(py.min(),py.max(),n),indexing='ij'); f=sg*F0+X.ravel()[:,None]*h1+Y.ravel()[:,None]*h2; a=(f>np.roll(f,1,1))&(f>=np.roll(f,-1,1)); b=(f<np.roll(f,1,1))&(f<=np.roll(f,-1,1)); g=(a.sum(1)==2); cp=np.where(a,f,9e9).min(1); cm=np.where(b,f,-9e9).max(1); mx=f.max(1); hx,hy=X[1,0]-X[0,0],Y[0,1]-Y[0,0]
        ln=[(k,int(lab[j,-1,k])) for k in range(len(px)) if lab[j,-1,k]>=0]; ga.append(dict(X=X,Y=Y,g=g.reshape(n,n),cp=cp.reshape(n,n),cm=cm.reshape(n,n),mx=mx.reshape(n,n),ln=ln,px=px,py=py,hx=hx,hy=hy))
    def solve(masks):
        par={}
        def fd(a):
            par.setdefault(a,a)
            while par[a]!=a: a=par[a]
            return a
        for j,G in enumerate(ga):
            L,_=label(masks[j],np.ones((3,3)))
            for k,v in G['ln']:
                p,q=(G['px'][k]-G['X'][0,0])/G['hx'],(G['py'][k]-G['Y'][0,0])/G['hy']; p,q=int(round(p)),int(round(q)); w=L[max(p-1,0):p+2,max(q-1,0):q+2]
                for m in set(w.ravel())-{0}: par[fd(('g',j,m))]=fd(('u',v))
        good={fd(('u',v)) for v in outer}; return [fd(('u',v)) in good for v in near]
    Z=[np.zeros((n,n),bool)]*2; A=solve(Z); B=solve([G['g']&(G['mx']<0) for G in ga]); D=solve([G['g']&(G['cp']<0) for G in ga]); C=[];wst=[]; rng=np.random.default_rng(0)
    for j,G in enumerate(ga):
        I=np.argwhere(G['g']); 
        for q in rng.permutation(len(I))[:nsamp]:
            p=tuple(I[q]); H=(G['X'][p]-G['X'].ravel())[:,None]*h1+(G['Y'][p]-G['Y'].ravel())[:,None]*h2; t=(G['cm'][p]-H.max(1)).reshape(n,n); m=[G2['g']&(G2['cp']<0) for G2 in ga]; m[j]=m[j]&(t<0); ok=all(o or not d for o,d in zip(solve(m),D)); C.append(ok)
            if not ok: wst.append((j+1,round(float(G['cp'][p]-G['cm'][p]),3)))
    return len(near),A,B,D,float(np.mean(C)),wst[:3],[int(G['g'].sum()) for G in ga]
if __name__=='__main__':
    tau=float(sys.argv[1]); s=BM(tau); L=[]
    for y in np.linspace(.12,.88,20):
        for xx in np.arange(18)/54+.004:
            r=J.comps(s,xx+.5j*y*tau)
            if r and not all(r[0]): L.append((xx,y))
    L=L[::max(1,len(L)//int(sys.argv[2]))]
    for xx,y in L: t,A,B,D,C,w,g=work(s,xx+.5j*y*tau); print("RES tau",tau,"c0 (%.3f,%.2f)"%(xx,y),"gas cells",g,"tips",t,"| A no gas",A,"| B lam>max",B,"| D any gas",D,"| C: fraction of gas points x with admissible path %.3f"%C,w,flush=True)
