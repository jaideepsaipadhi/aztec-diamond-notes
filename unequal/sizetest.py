"""Consequence of Theorem BB (and of AA for l=0): for w,b in the liquid region  |K_l^{-1}(b,w)| <= C(l) e^{N(c(y)-c(x))}/r-ish, uniformly in N, also for w on the 'bad' interface pieces (x=r v).
Exact twisted inverses (double-double). Printed: max over liquid b of q=|K_l^{-1}(b,w)| e^{-N(c(y)-c(x))} (1+|b-w|), for l=0 and four twists; and the direction x-y of the maximum. Bad local terms of order 1 would make q grow like e^{const N}."""
import sys
from twist2 import *
from levels2 import Lev
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree
tau=.4;a=(1.5,1.5,1.);t=.1; V=Lev(tau,a,nx=400,ny=80); g=V.g; e=1e-5; U=V.re[None]+1j*V.im[:,None]; lp=np.array([(np.log(g.t1(U-b+e)/g.t1(U-b-e)))/(2*e) for b in AL]); l0=np.array([np.log(abs(g.t1(V.c0-b))) for b in AL]); dx=V.re[1]-V.re[0]
Gx=np.zeros_like(V.G); Gx[:,1:-1]=(V.G[:,2:]-V.G[:,:-2])/(2*dx); Gx[:,0]=(V.G[:,1]-V.G[:,0])/dx; Gx[:,-1]=(V.G[:,-1]-V.G[:,-2])/dx; w_=Gx-1j*np.gradient(V.G,V.im,axis=0); A_,B_=lp[0]-lp[2],lp[1]-lp[2]; det=A_.real*B_.imag-A_.imag*B_.real; x1=(-w_.real*B_.imag+w_.imag*B_.real)/det; x2=(-A_.real*w_.imag+A_.imag*w_.real)/det
c_=V.G+(np.array([x1,x2,-x1-x2])*V.l).sum(0); sl=np.s_[2:-2,1:-1]; X1,X2,C_=x1[sl].ravel(),x2[sl].ravel(),c_[sl].ravel(); P2=np.concatenate([np.stack([X1,X2],1),-np.stack([X1,X2],1)]); C2=np.concatenate([C_,-C_]); k=(abs(P2)<2).all(1); P2,C2=P2[k],C2[k]; lin=LinearNDInterpolator(P2,C2); tree=cKDTree(P2)
def level(x):       # nan outside the liquid region (no curve point nearby)
    d,_=tree.query(x[:,:2]); v=lin(x[:,:2]); v[d>np.where(np.linalg.norm(x,axis=1)<.8,.3,.04)]=np.nan; return v
v1=np.array([.82,-.39,-.43]); v2=np.array([-.39,.82,-.43]); Y={'bad .95':.95*v1,'bad 1.1':1.1*v1,'bad2 .9':.9*v2,'good 1.4':1.4*v1,'tip .5':.5*v1,'centre':0*v1,'other':np.array([-.35,-.4,.75])}
if __name__=='__main__':
    print("RES level at the points",{k:round(float(level(y[None])[0]),3) for k,y in Y.items()},"lambda",{k:round(float(y@l0),3) for k,y in Y.items()})
    for N in map(int,sys.argv[1:]):
        A=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A); m=int(round(1.2*N)); m-=m%3; f1,f2=(-m,m,0),(m,-m,0); Bx=(X.B-1/3)/N; lev=level(Bx); ok=np.where(np.isfinite(lev))[0]; bs=[tuple(int(q) for q in X.B[i]) for i in ok]; W=[]
        for y in Y.values(): n=np.round(N*y).astype(int); n[2]=-n[0]-n[1]; W.append(tuple(int(q) for q in n+np.array([0,-1,0])))
        assert True; ly=level((np.array(W)+1/3)/N); rq=[(b,j) for j in range(len(W)) for b in bs]
        for l in ((0,0),(1.,0),(0,1.),(1.,-1.),(-1.5,1.5)):
            H=X if l==(0,0) else twisted(X,[(f1,-1,l[0]),(f2,1,l[1])]); Gm=abs(H.solve(W,rq)).reshape(len(W),-1); o=[]
            for j,nm in enumerate(Y):
                r=np.linalg.norm(X.B[ok]-np.array(W[j]),axis=1); q=np.minimum(9e99,Gm[j]*np.exp(-N*(ly[j]-lev[ok])))*(1+r); i=np.nanargmax(q); o.append("%s %.2f (%s)"%(nm,q[i],",".join("%.2f"%z for z in Bx[ok[i]][:2])))
            print("RES N",N,"l",l,"|"," | ".join(o),flush=True)
