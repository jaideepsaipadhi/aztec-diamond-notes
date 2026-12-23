"""Conjecture of Berggren-Nicoletti-Russkikh (arXiv 2508.04938, Remark 5.23): the cusp apices P_1..P_g determine t. Genus-2 test on a real Schottky double (../crossing/genus2.py), generic angles.
From the apices one knows X_pq(t)=grad log th(t+u(p)-u(q)) - grad log th(t) (real and imaginary parts of Z and vartheta). Algorithm: eta_pq = omega_{p-q} + X_pq.omega ; divisor on each inner oval = {x_i,x'_i};
D_q0 = positive part of div eta_{p0,q0} - div eta_{p0,qinf} ; t - t_ref = -sum_i int_{x_ref,i}^{x_i} omega.  t itself is used ONLY to produce X.
Control: X_{p0,q0} alone must have 2^g=4 preimages (swap x_i <-> x'_i on any set of ovals)."""
import sys,itertools,numpy as np
sys.path.insert(0,'../crossing')
from genus2 import F2,PAR
f=F2(**PAR); p0,q0,p8,q8=f.ang          # alternate on the outer oval
u=lambda x:f.A(x)
def grad(v): a=2*np.pi*f.k@np.asarray(v); return -2*np.pi*(f.w*np.sin(a))@f.k/(f.w*np.cos(a)).sum()
X=lambda t,p,q:grad(np.asarray(t)+u(p)-u(q))-grad(t)
def om(x):       # holomorphic differentials / dx, normalised so that u changes by the real integral on the outer oval
    return np.array([np.sum(1/(x[...,None]-c[:,1])-1/(x[...,None]-c[:,0]),-1)/(2j*np.pi) for c in f.cos])
def dlogE(x,a):  # d/dx log E(x,a)
    e=1e-5; return (np.log(f.E(x+e,a)/f.E(x,a))-np.log(f.E(x-e,a)/f.E(x,a)))/(2*e)
def oval(i,n=4000): ph=2*np.pi*np.arange(n)/n; z=f.c[i]+f.r[i]*np.exp(1j*ph); return ph,z,1j*(z-f.c[i])
def eta(z,Xv,p,q,sg): return dlogE(z,p)-dlogE(z,q)+sg*np.tensordot(Xv,om(z),1)
def zeros(i,Xv,p,q,sg):
    ph,z,dz=oval(i); g=eta(z,Xv,p,q,sg)*dz; j=np.angle((g**2).sum())/2; g=(g*np.exp(-1j*j)); im=abs(g.imag).max()/abs(g).max(); g=g.real; k=np.where(g*np.roll(g,-1)<0)[0]; h=ph[1]; return [ph[a]+h*g[a]/(g[a]-g[(a+1)%len(g)]) for a in k],im
def inte(i,a,b):  # real integral of omega on oval i from angle a to b (mod periods)
    s=np.linspace(0,1,2001); d=(b-a+np.pi)%(2*np.pi)-np.pi; z=f.c[i]+f.r[i]*np.exp(1j*(a+d*s)); v=om(z)*1j*(z-f.c[i])*d; return ((v[:,1:]+v[:,:-1])/2).sum(1)/2000
cd=lambda a,b:abs((a-b+np.pi)%(2*np.pi)-np.pi)
def split(t,sg):   # returns D_q0 (one angle per oval), D'_p0
    x=[];xp=[]
    for i in (0,1):
        A,_=zeros(i,X(t,p0,q0),p0,q0,sg); B,_=zeros(i,X(t,p0,q8),p0,q8,sg)
        if len(A)!=2 or len(B)!=2: return None
        c=[min(cd(a,b) for b in B) for a in A]; k=int(np.argmax(c)); x.append(A[k]); xp.append(A[1-k])
    return x,xp
if __name__=='__main__':
    rng=np.random.default_rng(5); 
    for sg in (1,-1): print("sign",sg,"zeros per oval, reality defect:",[(len(z),"%.0e"%im) for z,im in (zeros(i,X((.1,.27),p0,q0),p0,q0,sg) for i in (0,1))],"common zero of the two forms, distance per oval:",["%.0e"%min(cd(a,b) for a in zeros(i,X((.1,.27),p0,q0),p0,q0,sg)[0] for b in zeros(i,X((.1,.27),p0,q8),p0,q8,sg)[0]) for i in (0,1)])
    for sg in (1,-1):
        ref=split((0.,0.),sg)
        if ref is None: continue
        for s2 in (1,-1):
            bad=[]
            for _ in range(20):
                t=rng.random(2); S=split(t,sg)
                if S is None: bad.append(9.); continue
                r=s2*sum(inte(i,ref[0][i],S[0][i]) for i in (0,1)); d=r.real-t; bad.append(abs(d-np.round(d)).max())
            print("curve sign",sg,"orientation",s2,"recovered t: max error over 20 random t: %.1e, median %.1e"%(max(bad),np.median(bad)))
            if max(bad)<1e-2:
                t=np.array((.1,.27)); x,xp=split(t,sg); print("control: X_{p0,q0} at the 4 swapped parameters (all must agree), X_{p0,qinf} (must differ):")
                for sw in itertools.product((0,1),repeat=2): y=[xp[i] if sw[i] else x[i] for i in (0,1)]; tt=s2*sum(inte(i,ref[0][i],y[i]) for i in (0,1)).real; print("   t' =",np.round(tt%1,5),"X_00",np.round(X(tt,p0,q0),4),"X_0inf",np.round(X(tt,p0,q8),4))
