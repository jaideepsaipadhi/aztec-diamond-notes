"""Centre parametrix in the coordinate s, u=c0+s^2, with the type-dependent corrector.
root(u)=s Rt(u); h^2=hh(s)/s; G=dF/du = omega/du + x.l'; Gh=(1/2)dG/ds (=s F''). All smooth in s.
g_b = hh^{1/2} Gh^{-1/2} e^{phi} [bt + (1/N)( bt' T + bt'' s/(2 Gh) )], bt=th(-t+u-d(b)) prod E^{-1/3}, T=(1/(4Gh)) d/ds log(hh Theta^2/Gh), Theta=Th(z+D)/Th_odd(D). For w: phi -> -phi, so Gh -> -Gh, bt -> th(t+u+d(w)) prod E^{-1/3}."""
import sys
from szego2 import *
GX,GW=np.polynomial.legendre.leggauss(30)
class Cs(Sz):
    def __init__(s,*q):
        super().__init__(*q); t1=s.g.t1; c0=s.c0; e=1e-4; s.d1=(t1(e)-t1(-e))/(2*e)
        s.Rt2=lambda u:np.where(abs(u-c0)<1e-9,s.d1,t1(u-c0)/np.where(abs(u-c0)<1e-9,1,u-c0))*t1(u-np.conj(c0)); s.R0=np.sqrt(s.Rt2(np.array([c0]))[0]); s.Rt=lambda v:s.R0*np.sqrt(s.Rt2(c0+v*v)/s.R0**2)
        # match with the table at a point below c0
        v0=np.sqrt(-.05j+.004); u1=c0+v0**2; r1=s.root(np.array([u1]))[0]; s.sgn=np.sign(np.real(r1/(v0*s.Rt(np.array([v0]))[0]))); jj=lambda u:s.C*s.g.t4(u-s.P[1]-s.P[2])*s.g.t4(u-s.P[1]+s.P[2])/np.prod([t1(u-b) for b in AL],axis=0); jsg=np.sign(np.real((s.om(np.array([u1]))/s.root(np.array([u1]))/jj(np.array([u1])))[0])); s.J=lambda u:jsg*jj(u)
        s.omv=lambda v:s.sgn*v*s.Rt(v)*s.J(c0+v*v); s.etv=lambda v:t1(c0+v*v-s.f)/(s.sgn*v*s.Rt(v)); Ie=s.loc(np.array([u1]),s.eta,s.Ie)[0][0]; Io=s.loc(np.array([u1]),s.om,s.Io)[0][0]; s.I0=Io-s.int(lambda v:s.omv(v)*2*v,v0); s.E0=Ie-s.int(lambda v:s.etv(v)*2*v,v0); gr=s.gr; s.hh=lambda v:v*(gr[0]+gr[1])/2+(gr[0]-gr[1])/(2*s.X)*t1(c0+v*v-s.f)/(s.sgn*s.Rt(v)); s.h00=s.hh(np.array([1e-12]))[0]
    def int(s,f,v): return sum(w/2*v*f(np.array([v*(x+1)/2]))[0] for x,w in zip(GX,GW))
    def ab(s,v): u=s.c0+v*v; e=s.E0+s.int(lambda q:s.etv(q)*2*q,v); return np.array([(u+e/s.X)/2,(u-e/s.X)/2])
    def Io_(s,v): return s.I0+s.int(lambda q:s.omv(q)*2*q,v)
    def lp(s,u): e=1e-4; f=lambda q:np.log(s.g.t1(u+q-AL)/s.g.t1(u-AL)); return (8*(f(e)-f(-e))-(f(2*e)-f(-2*e)))/(12*e)
    def Gs(s,v,x): return s.omv(np.array([v]))[0]+x@s.lp(s.c0+v*v)
    def Gh(s,v,x): e=1e-3; f=lambda q:s.Gs(v+q,x); return (8*(f(e)-f(-e))-(f(2*e)-f(-2*e)))/(24*e)
    def sad(s,x):
        v=0j
        for _ in range(60):
            st=s.Gs(v,x)/(2*s.Gh(v,x)); st*=min(1,.05/abs(st)) if abs(st)>0 else 1; v-=st
            if abs(st)<1e-14: break
        return v
    def prep(s,N,n,kind):
        n=np.array(n,float); d=float(n@AL); x=(n-n.sum()/3)/N; v=s.sad(x); u=s.c0+v*v; sg=-1 if kind=='b' else 1; third=n.sum()/3*sg
        bt=lambda q:(s.h1.th(-s.t+q-d) if kind=='b' else s.h1.th(s.t+q+d))*np.prod([s.h1.E(b,q) for b in AL])**third if False else (s.h1.th(-s.t+q-d) if kind=='b' else s.h1.th(s.t+q+d))*np.exp(third*sum(np.log(s.h1.E(b,q)) for b in AL))
        e=1e-3; f0,fp,fm,f2,f3=[bt(u+k*e) for k in (0,1,-1,2,-2)]; b1=(8*(fp-fm)-(f2-f3))/(12*e); b2=(16*(fp+fm)-(f2+f3)-30*f0)/(12*e*e); ph=sg*N*(s.Io_(v)+x@np.array([np.log(s.h1.E(b,u)) for b in AL])); return dict(v=v,ab=s.ab(v),f=(f0,b1,b2),ph=ph,Gh=-sg*s.Gh(v,x),x=x,sg=sg,N=N)
    def amp(s,p,Th):      # Th: function of s giving Theta
        v,N=p['v'],p['N']; e=1e-3; H=lambda q:np.log(s.hh(np.array([q]))[0]/s.h00)+2*np.log(Th(q)/Th(v))-np.log(s.Gh(q,p['x'])/s.Gh(0j,p['x'])); dH=(H(v+e)-H(v-e))/(2*e); T=dH/(4*p['Gh']); f0,b1,b2=p['f']; lead=np.exp(.5*np.log(s.hh(np.array([v]))[0]/s.h00)-.5*np.log(p['Gh']/(-p['sg']*s.Gh(0j,p['x']*0)))); return lead*np.exp(p['ph']),f0,(b1*T+b2*v/(2*p['Gh']))/N
def Theta(S,z): zz=np.array(z)-np.round(z); return lambda D:(S.th((D+zz)[:,None])/S.th(zz.reshape(2,1))/S.th(D[:,None],True))[0]
if __name__=='__main__':
    tau=.4;a=(1.5,1.5,1.);t=.1; S=Cs(tau,a,t); hx=S.h1; I3=np.eye(3,dtype=int); a0=np.array([.7,.71])+.02j; Q=Theta(S,(.13,-.21))
    def K(w,b):
        d=np.array(b)-np.array(w); i,j=[k for k in range(3) if d[k]==1]; A,B=(i,j) if (i,j)!=(0,2) else (2,0); return hx.E(AL[A],AL[B])/(hx.th(t+(np.array(w)+I3[A])@AL)*hx.th(t+(np.array(w)+I3[B])@AL))
    for N in (20,40,80,160,320):
        o=[]
        for k,x in {'0':(0,0,0),'.02':(.02,-.01,-.01),'.05':(-.03,.05,-.02),'.1':(.1,-.06,-.04),'.3':(-.1,.3,-.2),'.6':(.6,-.3,-.3)}.items():
            n=np.round(N*np.array(x)).astype(int); n[2]=-n[0]-n[1]; w=n+np.array([0,-1,0]); A0=[];A1=[]; ref=None
            for i,j in ((0,1),(1,2),(2,0)):
                b=w+I3[i]+I3[j]; p=S.prep(N,b,'b'); ref=p['ph'] if ref is None else ref; p['ph']-=ref.real; l,f0,f1=S.amp(p,lambda q:Q(a0-S.ab(q))); A0.append(K(w,b)*l*f0*Q(a0-p['ab'])); A1.append(K(w,b)*l*(f0+f1)*Q(a0-p['ab']))
            m=max(map(abs,A1)); o.append("%s: %.1e / %.1e"%(k,abs(sum(A0))/m,abs(sum(A1))/m))
        print("RES N",N,"residual leading / with corrector |"," | ".join(o),flush=True)
