"""(1) eigenvalues of the convolution S_L(u,u'+1) dv'/(2 pi) on gamma against 1/(e^k+e^{+-L-k}), k in (2 pi/tau)(Z+1/2+-z)
(2) G >= 0 on Re u = 5/6 for a_1 = a_2; eigenvalues of M_L real >= 0; D_L = prod(1+lam)
(3) |Eh(iv)/Eh(iv-1)|^2 < 1.  (4) unequal sides: phase of G on the loop, D_L"""
import numpy as np,sys
sys.path.insert(0,'../hexproof')
from hexinv import Hx,AL,s_
from pinch import crit
n=240
for tau,z,L in ((.4,.37,.7),(.3,.11,0.),(.6,.8,-1.3)):
    h=Hx(tau,.2); v=tau*(np.arange(n)+.5)/n; S=np.array([[h.Th(z+(1+1j*(y-x))/2,L)/h.Th(z,L)/h.Eh(0.,1+1j*(y-x)) for y in v] for x in v])*tau/(2*np.pi*n)
    ev=np.sort(np.linalg.eigvalsh((S+S.conj().T)/2))[::-1][:6]; best=[]
    for sL in (1,-1):
        for sz in (1,-1): k=2*np.pi/tau*(np.arange(-9,10)+.5+sz*z); p=np.sort(1/(np.exp(k)+np.exp(sL*L-k)))[::-1][:6]; best.append((abs(p-ev).max(),sL,sz))
    print("tau",tau,"z",z,"L",L,"non-Hermitian part %.0e"%abs(S-S.conj().T).max(),"| eigenvalues",np.round(ev[:4],8),"| formula off by %.1e (sign of L %+d, of z %+d)"%min(best))
    r=abs(np.array([h.Eh(0.,1j*x)/h.Eh(0.,1j*x-1) for x in v]))**2; print("    max |Eh(iv)/Eh(iv-1)|^2 = %.6f"%r.max())
def M(tau,a,L,t=.23,th=None):
    h=Hx(tau,t); z=-t+.5*(a[0]-a[1]+a[2]); z-=round(z); th=crit(a,tau)[0] if th is None else th; v=tau*(np.arange(n)+.5)/n; u=th+1j*v
    R=lambda q:np.prod([(h.Eh(AL[k],q)/h.Eh(AL[k]+1,q))**float(s_[k]*a[k]) for k in range(3)],axis=0); G=R(u+1)/R(u); d=u[None,:]-u[:,None]; return h.Th(z+(1+d)/2,L)/h.Th(z,L)/h.Eh(0.,1+d)*G[None,:]*tau/(2*np.pi*n),G
for tau,a,L in ((.4,(12,12,9),.7),(.4,(10,10,7),0.),(.3,(20,20,14),-.5),(.3,(22,22,15),0.),(.4,(12,10,8),.7),(.4,(18,16,12),0.),(.3,(14,12,9),0.)):
    m,G=M(tau,a,L); ev=np.linalg.eigvals(m); ev=ev[np.argsort(-abs(ev))][:6]; w=abs(G)/abs(G).max(); print("tau",tau,"a",a,"L",L,"| max |arg G| where |G|>1e-3 max: %.1e"%abs(np.angle(G[w>1e-3])).max(),"| eigenvalues",np.array2string(ev,precision=3),"| D %.6g%+.1ei"%((lambda x:(x.real,x.imag))(np.linalg.det(np.eye(n)+m))))
