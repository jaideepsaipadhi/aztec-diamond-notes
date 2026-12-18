import numpy as np
from abs_curve_setup import cv, holes, kf
from abs_abel import integrate, newton_z
from gen_curve import oval_divisor_images
import sys
KK=(lambda z,w: kf(z,w).T) if 'T' in sys.argv else kf
out,info=oval_divisor_images(cv,holes,KK,[0,1],N=512)
N=512
def point(jh,pos):
    phis,r1,r2,sz,sw=cv.oval(holes[jh],N)
    p=int(np.floor(pos))%N; f=pos-np.floor(pos); q=(p+1)%N
    z=sz*np.exp(r1[p]*(1-f)+r1[q]*f); w=sw*np.exp(r2[p]*(1-f)+r2[q]*f)
    z=newton_z(complex(z),complex(w)); return z,complex(w)
Dpts={wi:[point(jh,pos) for (jh,pos,_) in info[wi]] for wi in info}
for wi in Dpts: print("white",wi,[(np.round(z,4),np.round(w,4)) for z,w in Dpts[wi]])
ztent={7:-5.88052797,8:-0.11103062}
def abel_from(tent,P,thetas=np.linspace(0.2,2*np.pi-0.2,24),R=1e5,M=4000):
    z0,w0=P; res=[]
    for th in thetas:
        for bend in (0.0,0.5,-0.5,1.0,-1.0):
            s=np.linspace(0,1,M)
            # log-spaced radial approach then straight segment, with a sideways bend
            W0=R*np.exp(1j*th)
            lw=np.log(W0)*(1-s)+np.log(w0+0j)*s+1j*bend*np.sin(np.pi*s)
            path=np.exp(lw)
            I,zend,_=integrate(path, complex(ztent[tent])+0j)
            if abs(zend-z0)<1e-6*max(1,abs(z0)):
                res.append(I.real%1)
                if len(res)>=3: return np.array(res)
    return np.array(res)
import pickle
U={}
for tent in (8,):
    for wi,pts in Dpts.items():
        for j,P in enumerate(pts):
            r=abel_from(tent,P)
            if len(r)==0: print("no path",tent,wi,j); continue
            spread=np.abs(((r-r[0])+.5)%1-.5).max()
            U[(tent,wi,j)]=r[0]; print(tent,wi,j,"Re u",r[0].round(5),"paths",len(r),"spread %.1e"%spread,flush=True)
pickle.dump(dict(U=U,Dpts=Dpts,S=out),open('abs_U%s.pkl'%('T' if 'T' in sys.argv else ''),'wb'))
