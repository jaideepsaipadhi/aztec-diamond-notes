"""Fit-free prediction for model g2b: labels from zig-zag monodromies, absolute KO divisor Abel image from p∞,1,
Riemann constants from Fay, then e(n) at the BN-aligned corner for n = 96..107."""
import numpy as np, pickle
from bn_frame import bn_K
from gen_curve import Curve, _aper, oval_divisor_images
import abs_curve_setup as S, abs_abel as A
d=pickle.load(open('g2b.pkl','rb')); al,be,ga=d['al'],d['be'],d['ga']; k,l=2,3
kf=lambda z,w: bn_K(z,w,al,be,ga,k,l); cv=Curve(None,None,k,l,kfun=kf); holes=d['holes']; ints=cv.interior
OA=np.array([_aper(cv,h,ints) for h in holes]); OAinv=np.linalg.inv(OA)
for M in (S,A): M.cv,M.holes,M.OAinv,M.ints=cv,holes,OAinv,ints
L=d['L']; myu=lambda e:(-L@e); E=lambda *kk: sum(np.eye(10)[i] for i in kk)
# labels from monodromies
wq0=[np.prod(ga[:,i])/np.prod(al[:,i]) for i in range(l)]; zp0=[np.prod(ga[j]) for j in range(k)]
wqi=[1/np.prod(be[:,i]) for i in range(l)];             zpi=[np.prod(al[j])/np.prod(be[j]) for j in range(k)]
def assign(vals,taufun,tents):
    order=np.argsort([taufun(v) for v in vals]); lab=[None]*len(vals)
    for pos,idx in enumerate(order): lab[idx]=tents[pos]
    return lab
q0=assign(wq0,lambda v:-np.log(abs(v)),[9,0,1]); p0=assign(zp0,lambda v:np.log(abs(v)),[2,3])
qi=assign(wqi,lambda v:np.log(abs(v)),[4,5,6]);   pi=assign(zpi,lambda v:-np.log(abs(v)),[7,8])
print("labels q0",q0,"p0",p0,"q∞",qi,"p∞",pi)
V=myu(2*E(*q0)-3*E(*p0)); print("V per 6 sizes",(V%1).round(5))
zstart=zpi[0]                                   # p∞,1 : w->inf branch with z = Πα_0/Πβ_0
def abel_from(P,R=1e5,M=4000):
    z0,w0=P
    for th in np.linspace(0.1,2*np.pi-0.1,40):
        for bend in (0.0,0.5,-0.5,1.0,-1.0,1.5,-1.5,2.0,-2.0,3.0,-3.0):
            s=np.linspace(0,1,M); W0=R*np.exp(1j*th)
            path=np.exp(np.log(W0)*(1-s)+np.log(w0+0j)*s+1j*bend*np.sin(np.pi*s))
            I,zend,_=A.integrate(path,complex(zstart))
            if abs(zend-z0)<1e-6*max(1,abs(z0)): return I.real%1
    return None
N=4096
_,info=oval_divisor_images(cv,holes,kf,[0],N=N)
uabs={}; uD=np.zeros(2)
for jh,pos,_ in info[0]:
    phis,r1,r2,sz,sw=cv.oval(holes[jh],N); p=int(pos)%N; f=pos-int(pos)
    z=sz*np.exp(r1[p]*(1-f)+r1[(p+1)%N]*f); w=sw*np.exp(r2[p]*(1-f)+r2[(p+1)%N]*f)
    P=(A.newton_z(complex(z),complex(w)),complex(w)); u=abel_from(P); print("divisor point oval",jh,np.round(P,4),"u",u)
    uabs[jh]=u; uD+=u
# Fay Riemann constants
kk=np.fft.fftfreq(N,1.0/N); Kre=np.full(2,0.5)
for jh,pos,_ in info[0]:
    phis,r1,r2,sz,sw=cv.oval(holes[jh],N); z,w=sz*np.exp(r1),sw*np.exp(r2)
    dz=z*np.real(np.fft.ifft(1j*kk*np.fft.fft(r1))); Pw=cv.Pw(z,w)
    om=(np.array([z**a*w**b/(z*w*Pw)*dz for (a,b) in ints]).real*(2*np.pi/N)).T@OAinv
    F=np.cumsum(om,0)-om/2; Fd=np.array([np.interp(pos,np.arange(N),F[:,c]) for c in range(2)])
    u=uabs[jh][None,:]+F-Fd[None,:]; ls=np.sign(om[:,jh].sum())
    for j in range(2):
        if j!=jh: Kre[j]-=ls*(om[:,jh]*u[:,j]).sum()
print("Re K",(Kre%1).round(5))
e96=(16*V-Kre-uD+myu(E(q0[0])-E(p0[1])))%1
pred={96:e96}
for n in range(96,107): pred[n+1]=(pred[n]+myu(E(qi[n%3])-E(p0[n%2])))%1
print("PREDICTED aligned phases:"); [print(n,pred[n].round(4)) for n in range(96,108)]
pickle.dump(dict(pred=pred,labels=(q0,p0,qi,pi)),open('g2b_pred.pkl','wb'))
