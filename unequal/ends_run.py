import io,contextlib,sys
import numpy as np
from onegas_weight import tab
from pinch import P,Q
def low(a,tau): F,l,D=tab(a,tau,2400); m=(F>np.roll(F,1))&(F>=np.roll(F,-1)); i=np.where(m)[0]; k=i[F[i].argmin()]; return F[k],k*2/2400,len(i)
def th1(u,q,K=14): n=np.arange(K); c=(-1.)**n*2*q**((n+.5)**2); m=(2*n+1); return c,m
class Fn:   # holomorphic log derivatives of F and l_k, series; u complex
    def __init__(s,a,tau): s.a=a; s.qh=np.exp(-np.pi*tau/2); s.q=np.exp(-np.pi*tau); s.tau=tau
    def lg(s,u,q,sc):   # value (complex log) and three derivatives of log theta1(sc*pi*u)
        c,m=th1(0,q); w=sc*np.pi*u; f=[(c*np.sin(m*w)).sum(),(c*m*np.cos(m*w)).sum(),-(c*m**2*np.sin(m*w)).sum(),-(c*m**3*np.cos(m*w)).sum()]; k=sc*np.pi; r1=f[1]/f[0]; r2=f[2]/f[0]; r3=f[3]/f[0]; n0=(c*m).sum()*k
        return np.array([np.log(abs(f[0]/n0)),k*r1,k*k*(r2-r1**2),k**3*(r3-3*r1*r2+2*r1**3)])
    def F(s,u): return sum(s.a[k]*(s.lg(u-P[k],s.qh,.5)-s.lg(u-Q[k],s.qh,.5)) for k in range(3))
    def l(s,u): L=[s.lg(u-b,s.q,1.) for b in (1/6,1/2,5/6)]; return np.array([L[0]-L[2],L[1]-L[2]])
    def Fx(s,x,u): return s.F(u)+x@s.l(u)
for tau,a1,a2 in ((.3,1,.85),(.6,1,.95),(.4,1,.8),(.4,1,1),(.7,1,1)):
    lo,hi=.3,a2
    for _ in range(40):
        m=(lo+hi)/2; v=low((a1,a2,m),tau); lo,hi=(lo,m) if v[0]>0 and v[2]==3 else (m,hi)
    a3=hi; th=low((a1,a2,a3),tau)[1]
    for _ in range(30):   # refine a3, th: F(th)=F'(th)=0
        f=Fn((a1,a2,a3),tau); g=f.F(th+.5j*tau); dF=(f.lg(th+.5j*tau-P[2],f.qh,.5)-f.lg(th+.5j*tau-Q[2],f.qh,.5)); a3-=g[0].real/dF[0].real; th-=(g[1]/g[2]).real
    f=Fn((a1,a2,a3),tau); u0=th+.5j*tau; g=f.F(u0); l=f.l(u0).real; T=np.linalg.solve(np.array([l[:,1],l[:,2]]),-np.array([0,g[2].real])); q=f.Fx(-T,u0+1)[3].real; A=f.Fx(-T,u0)[2].real; J=np.linalg.inv(np.array([l[:,1],l[:,2]]))
    def vals(p,r):
        x=-T+J@np.array([p,r]); s=(-r+1j*np.sqrt(complex(2*p*q-r*r)))/q; u=u0+1+s
        for _ in range(40): v=f.Fx(x,u); u=u-v[1]/v[2]
        ua=u0
        for _ in range(40): v=f.Fx(x,ua); ua=ua-(v[1]/v[2]).real
        L=x@l[:,0]; return f.Fx(x,u)[0].real-L,f.Fx(x,ua)[0].real-L,u
    e=1e-3; k4=((f.Fx(-T,u0+1+e)[3]-f.Fx(-T,u0+1-e)[3])/(2*e)).real
    def vals(p,r,s0):
        x=-T+J@np.array([p,r]); u=u0+1+s0; ua=u0
        for _ in range(60): v=f.Fx(x,u); u=u-v[1]/v[2]; w=f.Fx(x,ua); ua=ua-(w[1]/w[2]).real
        L=x@l[:,0]; return f.Fx(x,u)[0].real-L,w[0].real-L,u
    if abs(q)>1e-3:
        sg=np.sign(q); root=lambda p,r:(-r+1j*np.sqrt(complex(2*p*q-r*r)))/q; print("GENERIC tau",tau,"a3 %.5f th %.4f"%(a3,th),"| A/F'' = %.6f, q = %.2f, K = %.1f"%(A/g[2].real,q,k4))
        cf=lambda p,r:-p*r/q+r**3/(3*q*q)+k4*(p*p/(6*q*q)-p*r*r/(3*q**3)*1.0+0*p)
        for e in (.03,.01,.003): o=[]; [o.append((lambda t:t[0]/(-p*r/q+r**3/(3*q*q)))(vals(p,r,root(p,r)))) for p,r in ((sg*e*e*abs(q)/4,.7*e*abs(q)/4),(sg*e*e*abs(q)/4,-.7*e*abs(q)/4))]; print("   scale %.3f: (c-L)/leading term, r>0 and r<0: %.4f %.4f"%(e,*o))
        w=.03*abs(q)/4; m=[]
        for t in np.geomspace(1.0001,60,40): p=sg*t*w*w/(2*abs(q)); c,V,u=vals(p,w,root(p,w)); m.append((V-c)/(w**3/(6*q*q)))
        m=np.array(m); print("   liquid part of the line r = w0: min (V_a-c)/(w0^3/6q^2) = %.3f, increasing: %s"%(m.min(),bool((np.diff(m)>0).all())))
        for e in (3e-3,1e-3,3e-4): p=sg*abs(q)*e; pred=-q*(1/(2*abs(A))-k4/(6*q*q))*p; rs=pred*np.linspace(-1,3,161); z=np.array([(lambda t:t[1]-t[0])(vals(p,r,root(p,r))) for r in rs]); i=np.where((z[:-1]>0)!=(z[1:]>0))[0]; print("   {V_a = c}: r/r_predicted at p/|q| = %.0e:"%e,[round(float((rs[j]+rs[j+1])/2/pred),3) for j in i])
    else:
        print("CUSP tau",tau,"a3 %.5f th %.4f"%(a3,th),"| A/F'' = %.6f, q = %.0e, k = %.1f"%(A/g[2].real,q,k4)); K=abs(k4)
        for e in (.01,.003,.001): r=e*K/10; a_=vals(0,-r,1j*np.sqrt(6*r/K)); b_=vals(0,r,np.sqrt(6*r/K)); print("   scale %.3f: beyond the tip (c-L)/(3r^2/2k) = %.4f; before it (V_max-L)/(3r^2/2k) = %.4f"%(e,a_[0]/(1.5*r*r/K),b_[0]/(1.5*r*r/K)))
        w=.002*K/10; p0=2/3*w*np.sqrt(2*w/K); m=[]; prev=None
        for t in np.geomspace(1.05,60,400):
            p=t*p0
            if prev is None: R=np.roots([-K/6,0,w,p]); prev=R[np.argmax(R.imag)]
            c,V,u=vals(p,w,prev); prev=u-(u0+1); assert prev.imag>1e-6; m.append((V-c)/(w*w/(2*K)))
        m=np.array(m); print("   liquid part of the line r = w0: min (V_a-c)/(w0^2/2k) = %.3f, increasing: %s"%(m.min(),bool((np.diff(m)>0).all())))
