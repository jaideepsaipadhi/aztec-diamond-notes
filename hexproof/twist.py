"""PREDICTION for the plain regular hexagon (one angle per family 1/6,1/2,5/6; parameters tau,t; side N):
 E e^{l h(f0)} for a face f0 in the gas facet = Loc(l; f0) * Th_l(z)/Th_0(z), Th_l(v)=sum_k exp(l k - (2 pi/tau)(k+v)^2), z = -t+N/2 mod 1, Loc independent of N for fixed f0 (up to e^{-kappa N}) and of the parity of N.
Test without knowing Loc: D(N) = E_N e^{l h}/ [Th_l(z_N)/Th_0(z_N)] must agree for N and N' (both parities).  Only exact determinants are used."""
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from flint import arb,acb,arb_mat,ctx
from hp_hex import *
def edges_cut(W,B):      # path of faces f0=(0,0,0),(1,-1,0),(2,-2,0),...: edges crossed separate (m,-m,0) and (m+1,-m-1,0); common neighbours: white (m,-m-1,0) , black (m+1,-m,0)
    o=[]; ib={b:i for i,b in enumerate(B)}; iw={w:i for i,w in enumerate(W)}
    for m in range(0,60):
        w=(m,-m-1,0); b=(m+1,-m,0)
        if w in iw and b in ib: o.append((iw[w],ib[b]))
    return o
def mgf(a):
    tau,t,N,l=a; ctx.prec=300; h=HP(tau,t); B,W=region(N); K=kmat(h,N,B,W); K=arb_mat([[K[i,j].real for j in range(len(B))] for i in range(len(W))]); d0=K.det(); f=arb(l).exp()
    for i,j in edges_cut(W,B): K[i,j]=K[i,j]*f
    return str((K.det()/d0).str(40,radius=False))
if __name__=='__main__':
    ls=(.5,-.5,1.); tt=[(.2,.1),(.3,.1),(.3,.37),(.45,.1)]; Ns=(2,3,4,5,6,7,8,9)
    J=[(tau,t,N,l) for tau,t in tt for N in Ns for l in ls]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(mgf,J,chunksize=2)))
    ctx.prec=200
    for tau,t in tt:
        h=HP(tau,t)
        for l in ls:
            best=None
            for sg in (1,-1):
                v=[]
                for N in Ns:
                    z=-arb(t)+arb(N)/2; z=z-round(float(z)); v.append(float(arb(R[tau,t,N,l])/(h.Th(acb(z),sg*l)/h.Th(acb(z),0)).real))
                v=np.array(v); 
                # the height label k may shift by an integer with N: allow e^{l m(N)}
                lg=np.log(np.abs(v)); fr=[((x-lg[-1]+l/2)%l)-l/2 if l>0 else ((x-lg[-1]-l/2)%(-l))+l/2 for x in lg]; e=max(abs(np.array(fr[-4:])))
                if best is None or e<best[0]: best=(e,sg,fr,[round((x-lg[-1]-y)/l) for x,y in zip(lg,fr)])
            print("tau",tau,"t",t,"l",l,"sign",best[1],"log D(N)-log D(9), N=2..8:",' '.join('%+.1e'%x for x in best[2][:-1]),"integer labels",best[3][:-1],flush=True)
