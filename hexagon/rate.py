"""Decay rate of the theta-dependence of K_U^-1(rho,alpha) once the dents have crossed.  Single entry = double integral over exp N(Phi_R(u)-Phi_L(v)):
saddles s_R, s_L (term going round the bubble) + residue at u=v, whose exponent Phi_R-Phi_L is a combination of dlog z, dlog lam (direct path), critical point u*.
rate = |int_{u*}^{s_R} f_R|/3 + |int_{u*}^{s_L} f_L|/3  (f = action differential of gnotch.s_gen, one period = 3 units).  No free parameter."""
import numpy as np,pickle,sys,json,re
from scipy.integrate import quad
from scipy.optimize import brentq
from steplaw import labelled
from gnotch import s_gen
from rot import rotT
P=np.pi
def act(T,t,eta):
    M=1j*t*np.arange(-12,13); X,Y,K=(np.array(list(T[F].values())) for F in 'XYK')
    g=lambda u:(P/np.sin(P*(u+M))).sum().real; h=lambda u:(P/np.tan(P*(u+M))).sum().real
    return lambda u: sum(-g(u-p)-g(u-q)+g(u-r)-(h(u-r)-h(u-p))+eta*(h(u-q)-h(u-p)) for p,q,r in zip(K,Y,X))
def rate(W,ty,a,b):
    T,_,_=labelled(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']; T1=rotT(T)
    kR,kL,TL,sh=(b,a,T1,0) if ty=='B' else (a,b,rotT(T1),1)
    sR=s_gen(T,t,1-kR/54); sL=s_gen(TL,t,1-kL/54)+sh; fR=act(T,t,1-kR/54); fl=act(TL,t,1-kL/54); fL=lambda u: fl(u-sh)
    crossed=(sL>sR) if ty=='B' else (sR>sL)
    if not crossed: return dict(sR=sR,sL=sL,rate=0.)
    lo,hi=sorted((sR,sL)); D=lambda u:fR(u)+fL(u); us=brentq(D,lo,hi)
    A,B=quad(fR,us,sR)[0]/3,quad(fL,us,sL)[0]/3
    return dict(sR=round(sR,5),sL=round(sL,5),ustar=round(us,5),partR=round(A,6),partL=round(B,6),rate=round(abs(A)+abs(B),6))
if __name__=='__main__':
    import kernel
    D={}
    for l in open('ker.out'):
        m=re.match(r'(\w+) N (\d+) (\w) \((\d+), (\d+)\) .*: (\S+)',l)
        if m: D.setdefault((m[1],m[3],int(m[4]),int(m[5])),{})[int(m[2])]=float(m[6])
    for k,v in D.items():
        r=rate(*k); m=[np.log(v[a]/v[b])/54-.5*np.log(b/a)/54 for a,b in ((54,108),(108,162))]
        print(k,r,"| measured (with N^-1/2 prefactor) %.5f %.5f"%tuple(m),flush=True)
