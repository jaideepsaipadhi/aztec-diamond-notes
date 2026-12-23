"""(cut test) for EVERY gas point x: does removing Z_x cut a crossing strip {lam>c+} of G into two parts of >=4 raster cells each? Blocked shapes: G = gas region, cells of G with lam<c+ (one chart) = components A_1,A_2,.. of {lam<=c+} in G, separated by the crossing strips {lam>c+}.
For every gas point x: Z_x={x' in G: lam(x')+d(x,x')<=c-(x)} (convex). Does Z_x ever meet two different components A? If not, it cannot separate a strip. Also: how far Z_x reaches into a strip, relative to the largest lam-c+ on the strip."""
import numpy as np,sys
from scipy.ndimage import label
import j0scan as J
src=open('signs_oval.py').read(); i=src.index("    sc=lambda"); ns={}; exec(src[:i]+"    return F,h1,h2,x1,x2\n",ns); BM=ns['BM']; run=ns['run']
def go(s,c0,n=91,nt=256):
    F,h1,h2,px,py=run(s,c0,1024); st=1024//nt; f0,a,b=F[::st],h1[::st],h2[::st]; out=[]
    for sg in (1,-1):
        X,Y=np.meshgrid(np.linspace((sg*px).min(),(sg*px).max(),n),np.linspace((sg*py).min(),(sg*py).max(),n),indexing='ij'); f=sg*f0+X.ravel()[:,None]*a+Y.ravel()[:,None]*b; M=(f>np.roll(f,1,1))&(f>=np.roll(f,-1,1)); m=(f<np.roll(f,1,1))&(f<=np.roll(f,-1,1)); g=M.sum(1)==2; cp=np.where(M,f,9e9).min(1); cm=np.where(m,f,-9e9).max(1); G=g.reshape(n,n); L,_=label(G&(cp.reshape(n,n)>=0),np.ones((3,3))); S,ns_=label(G&(cp.reshape(n,n)<0),np.ones((3,3)))
        ids=[k for k in range(1,L.max()+1) if (L==k).sum()>=6]; Lr=L.ravel()[g]; xs,ys=X.ravel()[g],Y.ravel()[g]; H=xs[:,None]*a+ys[:,None]*b; two=0; dep=0.; cut=0; tst=0; cpg=cp[g]; cmg=cm[g]; mxB=max(1e-9,(-cpg).max())
        # strips that touch two components
        for q in range(len(xs)):
            t=cmg[q]-(H[q]-H).max(1); Z=t>=0; ZB=np.zeros(n*n,bool); ZB[np.where(g)[0][Z]]=True; ZB=ZB.reshape(n,n)
            if (ZB&(S>0)).any():
                for v in np.unique(S[ZB&(S>0)]):
                    R,_=label((S==v)&~ZB,np.ones((3,3))); sz=np.bincount(R.ravel())[1:]; cut+=(sz>=4).sum()>1; tst+=1
            k={int(v) for v in np.unique(Lr[Z]) if v in ids}; two+=len(k)>1
            if (Z&(cpg<0)).any(): dep=max(dep,float((-cpg[Z&(cpg<0)]).max()/mxB))
        out.append((len(xs),len(ids),two,round(dep,3),cut,tst))
    return out
if __name__=='__main__':
    tau=float(sys.argv[1]); s=BM(tau); L=[]
    for y in np.linspace(.12,.88,20):
        for xx in np.arange(18)/54+.004:
            r=J.comps(s,xx+.5j*y*tau)
            if r and not all(r[0]): L.append((xx,y))
    L=L[::max(1,len(L)//int(sys.argv[2]))]; T=0;W=0;D=0;K=[];U=0;V=0;N=0
    for xx,y in L:
        for g,k,t,d,cu,ts in go(s,xx+.5j*y*tau):
            K.append(k);U+=cu;V+=ts;N+=g
            if k>1: T+=g;W+=t;D=max(D,d)
    print("RES tau",tau,"blocked shapes",len(L),"| gas points x (all regions)",N,"| pairs (x, strip) where Z_x touches the strip",V,"| strip cut in two:",U,flush=True)
