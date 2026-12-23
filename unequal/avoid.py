"""(J0): can the interface of a cell {lam>c+, pair ij} run from the centre to the side x_k=a_k without touching the closed gas regions?  Fast version on a fine grid.
Outside gas regions c+-lam sign: from the merge structure on S; here a point x is in a cell iff lam > c(x) (liquid) or lam > F at the lower-merge point (frozen).  Liquid: c(x)=F_x at the interior critical point; found by inverting the map u->x(u) on the grid of S_+ (each liquid x is x(u) for one u).
So work in the u-plane: Delta(u)=F_{x(u)}(u)-x(u).l(c0) on S_+; x(u) from dF_x(u)=0. The liquid part of the cells = {Delta<0}; components; does each of the three components that end at c0 contain a path from c0 to the outer oval? (O_j = boundary to the gas regions, so the path stays off the ovals O_j.)"""
import numpy as np
from scipy.ndimage import label
from levels2 import Lev,AL
for tau,a in [(.3,(1.5,1.5,1.)),(.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.4,(2.5,2.,1.5)),(.65,(1.5,1.5,1.)),(.5,(1.375,1.375,1.)),(.8,(2.,2.,1.)),(.65,(3.,2.5,1.)),(.3,(1.3,1.3,1.)),(.5,(2.2,1.4,1.2)),(1.,(2.,2.,1.)),(1.,(3.,2.5,2.))]:
    try: S=Lev(tau,a,nx=400,ny=80)
    except IndexError: print("RES tau",tau,"a",a,"below threshold"); continue
    g=S.g; e=1e-5; U=S.re[None]+1j*S.im[:,None]; lp=np.array([(np.log(g.t1(U-b+e)/g.t1(U-b-e)))/(2*e) for b in AL]); l0=np.array([np.log(abs(g.t1(S.c0-b))) for b in AL])
    dx=S.re[1]-S.re[0]; Gx=np.zeros_like(S.G); Gx[:,1:-1]=(S.G[:,2:]-S.G[:,:-2])/(2*dx); Gx[:,0]=(S.G[:,1]-S.G[:,0])/dx; Gx[:,-1]=(S.G[:,-1]-S.G[:,-2])/dx; Gy=np.gradient(S.G,S.im,axis=0); w=Gx-1j*Gy      # dG = Re(w du)
    # solve w + x1(l1'-l3')+x2(l2'-l3')=0 (2 real eq)
    A,B=lp[0]-lp[2],lp[1]-lp[2]; det=A.real*B.imag-A.imag*B.real; x1=(-w.real*B.imag+w.imag*B.real)/det; x2=(-A.real*w.imag+A.imag*w.real)/det; x=np.array([x1,x2,-x1-x2]); D=S.G+(x*(S.l-l0[:,None,None])).sum(0)
    D=D[2:-2]; im=S.im[2:-2]; M=np.stack([D<0,-D<0]); ny,nx=D.shape; jc=np.searchsorted(im,S.c0.imag)      # sheet 1: x->-x, F->-F
    # union over the two sheets, glued across the cut Im u<Im c0 at the seam
    idx=np.arange(2*ny*nx).reshape(2,ny,nx); import scipy.sparse as sp; from scipy.sparse.csgraph import connected_components as cc
    E=[]
    for sh in (0,1):
        E.append(np.stack([idx[sh,1:].ravel(),idx[sh,:-1].ravel()],1)[(M[sh,1:]&M[sh,:-1]).ravel()]); E.append(np.stack([idx[sh,:,1:].ravel(),idx[sh,:,:-1].ravel()],1)[(M[sh,:,1:]&M[sh,:,:-1]).ravel()])
        r=np.arange(ny); to=np.where(r<jc,1-sh,sh); k=M[sh,r,-1]&M[to,r,0]; E.append(np.stack([idx[sh,r,-1],idx[to,r,0]],1)[k])
    E=np.concatenate(E); _,lab=cc(sp.coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(idx.size,)*2),directed=False); lab=np.where(M,lab.reshape(M.shape),-1); near=set()
    rr=.05*tau; dist=abs((((U[2:-2]-S.c0).real+.5)%1-.5)+1j*(U[2:-2]-S.c0).imag); near={int(v) for sh in (0,1) for v in lab[sh][(dist<rr)&(dist>rr/3)] if v>=0}; near=[v for v in near if ((lab==v).sum()>30)]
    out=[]
    for v in near: s=lab==v; out.append("%d cells, reaches outer oval: %s"%(s.sum(),bool(s[:,0].any())))
    print("RES tau",tau,"a",a,"liquid cells {lam>c} at the centre:",len(near),"|"," ; ".join(out),flush=True)
