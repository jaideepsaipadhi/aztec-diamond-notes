import numpy as np, pickle, sys
import abs_curve_setup as S
from bn_frame import bn_K
from gen_curve import Curve, _aper, oval_divisor_images
d=pickle.load(open('g1b.pkl','rb'))
kf=lambda z,w: bn_K(z,w,d['al'],d['be'],d['ga'],2,2)
cv=Curve(None,None,2,2,kfun=kf); holes=d['holes']; ints=cv.interior
OA=np.array([_aper(cv,h,ints) for h in holes]); OAinv=np.linalg.inv(OA)
S.cv,S.holes,S.OAinv,S.ints=cv,holes,OAinv,ints
import abs_abel as A
A.cv,A.holes,A.OAinv,A.ints=cv,holes,OAinv,ints
L=d['L']; myu=lambda eps:(-L@eps); E=lambda *ks: sum(np.eye(8)[k] for k in ks)
print("V_th per N (q0={7,0}, p0={1,2}):",(myu(2*E(7,0)-2*E(1,2))%1).round(5))
bmax=cv.exps[:,1].max(); amin=cv.exps[:,0].min(); amax=cv.exps[:,0].max()
c=np.zeros(amax-amin+1,complex)
for (a,b),co in zip(cv.exps,cv.coef):
    if b==bmax: c[a-amin]+=co
zr=np.sort(np.roots(c[::-1]).real); print("z roots at w=inf",zr)
N=512
def point(jh,pos):
    phis,r1,r2,sz,sw=cv.oval(holes[jh],N); p=int(np.floor(pos))%N; f=pos-np.floor(pos); q=(p+1)%N
    z=sz*np.exp(r1[p]*(1-f)+r1[q]*f); w=sw*np.exp(r2[p]*(1-f)+r2[q]*f); return A.newton_z(complex(z),complex(w)),complex(w)
def abel_from(z_t,P,R=1e5,M=4000,need=3):
    z0,w0=P; res=[]
    for th in np.linspace(0.1,2*np.pi-0.1,40):
        for bend in (0.0,0.5,-0.5,1.0,-1.0,1.5,-1.5,2.0,-2.0,3.0,-3.0):
            s=np.linspace(0,1,M); W0=R*np.exp(1j*th)
            path=np.exp(np.log(W0)*(1-s)+np.log(w0+0j)*s+1j*bend*np.sin(np.pi*s))
            I,zend,_=A.integrate(path, complex(z_t))
            if abs(zend-z0)<1e-6*max(1,abs(z0)):
                res.append(I.real%1)
                if len(res)>=need: return np.array(res)
    return np.array(res)
out={}
for lab,K in (("row",kf),("col",lambda z,w: kf(z,w).T)):
    _,info=oval_divisor_images(cv,holes,K,[0,1],N=N)
    for wi in (0,1):
        P=point(*info[wi][0][:2])
        for zt in zr:
            r=abel_from(zt,P); out[(lab,wi,round(zt,4))]=r[0] if len(r) else None
            print(lab,wi,"P",np.round(P,4),"from z_t",round(zt,4),"Re u",None if not len(r) else r[0].round(5),"n",len(r),flush=True)
pickle.dump(out,open('g1b_abs.pkl','wb'))
