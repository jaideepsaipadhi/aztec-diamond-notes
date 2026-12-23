"""Genus-2 double cover for a centred hexagon beyond the threshold (one-angle class, half-widths a=(a1,a2,a3)).
omega = h du, h = C sqrt(th1(u-c0)th1(u-c0bar)) th4(u-D-e) th4(u-D+e)/prod th1(u-al_k): double zeros of h^2 on the inner oval, omega vanishes at the branch points.
Unknown c0 (2 real), D, e with 2Re c0+4D-2 sum al in Z.  Conditions: |residues| : a_1:a_2:a_3; real period over an inner oval = 0.
eta = th1(u-f)/sqrt(th1(u-c0)th1(u-c0bar)) du, the odd holomorphic differential.  Q11+Q12=2pi/tau, Q11-Q12 = 2 pi |int_oval eta|/|int_V eta|, V = vertical cycle. Facet heights: H = (1/2 pi i) int_V omega, residues of omega = a_k."""
import numpy as np
from scipy.optimize import fsolve,least_squares
AL=np.array([1/6,1/2,5/6])
class G2:
    def __init__(s,tau): s.tau=tau; s.q=np.exp(-np.pi*tau); s.n1=801
    def t1(s,u): return sum((-1)**k*2*s.q**((k+.5)**2)*np.sin((2*k+1)*np.pi*u) for k in range(12))
    def t4(s,u): return 1+sum(2*(-1)**k*s.q**(k*k)*np.cos(2*np.pi*k*u) for k in range(1,12))
    def sq(s,path,c0):   # continuous square root of th1(u-c0)th1(u-c0bar) along a path
        w=s.t1(path-c0)*s.t1(path-np.conj(c0)); ph=np.unwrap(np.angle(w)); return np.sqrt(abs(w))*np.exp(.5j*ph)
    def h(s,path,P): c0,D,e=P; return s.sq(path,c0)*s.t4(path-D-e)*s.t4(path-D+e)/np.prod([s.t1(path-a) for a in AL],axis=0)
    def res(s,P):
        c0,D,e=P; o=[]
        for k,a in enumerate(AL): o.append(abs(s.t1(a-c0))*np.real(s.t4(a-D-e)*s.t4(a-D+e))/abs(np.prod([s.t1(a-b) for b in AL if b!=a])))
        return np.array(o)/s.d1
    def oval(s,f,P): x=np.linspace(0,1,s.n1); y=f(x+1j*s.tau/2,P); return np.trapezoid(y,x),y
    def solve(s,a,sols=12,seed=0,alln=False):
        s.d1=np.pi*sum((-1)**k*2*(2*k+1)*s.q**((k+.5)**2) for k in range(12)); a=np.array(a,float); rng=np.random.default_rng(seed); out=[]
        for n in (0,1,2,3) if alln else (0,):
            def eq(v):
                P=(v[0]+1j*v[1],(AL.sum()-v[0])/2+n/4,v[2]); r=s.res(P); I,y=s.oval(s.h,P); m=abs(y).mean(); ph=y[np.argmax(abs(y))]; ph/=abs(ph); return [r[0]*a[2]/(r[2]*a[0])-1,r[1]*a[2]/(r[2]*a[1])-1,np.real(I/ph)/m]
            for _ in range(sols):
                v0=[rng.random(),rng.uniform(.05,.45)*s.tau,rng.uniform(0,.5)]
                try: r=least_squares(eq,v0,bounds=([-.5,.002*s.tau,-.6],[1.5,.498*s.tau,.6]),xtol=1e-14,ftol=1e-14)
                except Exception: continue
                if max(abs(r.fun))<1e-9:
                    v=r.x; key=(n,round(v[0]%1,5),round(v[1],6),round(abs(v[2])%1,5))
                    if key not in [o[0] for o in out]: out.append((key,(v[0]+1j*v[1],(AL.sum()-v[0])/2+n/4,v[2])))
        return out
    def Q(s,P):
        c0=P[0]; best=[]
        for f in (c0.real,c0.real+.5):
            e=lambda path,P: s.t1(path-f)/s.sq(path,c0); X,y=s.oval(e,P); o=[]
            for r in (c0.real+.25,c0.real+.7): v=np.linspace(0,s.tau/2,s.n1); z=e(r+1j*v,P); Y=2*np.trapezoid(z,v)*1j; o.append(Y)
            if f!=c0.real: continue      # eta lives on the same cover as omega iff f = Re c0 (n even)
            best.append((f,abs(X),[abs(np.imag(k)) for k in o],abs(X.imag/X) if False else 0,2*np.pi*abs(X)/abs(o[0].imag)))
        return best
    def predict(s,a):
        S=s.solve(a); P=S[0][1]; q=s.Q(s,P)[0][4] if False else s.Q(P)[0][4]; r0=s.res(P); C=a[2]/r0[2]; H=[]
        for r in (P[0].real+.21,P[0].real+.77,P[0].real+.93):
            v=np.linspace(0,s.tau/2,4001)[1:-1]; v=np.linspace(0,s.tau/2,4001); z=s.h(r+1j*v,P); ph=1 # real on the real axis at v=0
            z=z*np.sign(z[0].real); H.append(C*np.imag(1j*np.trapezoid(z,v))/np.pi)
        return S,P,s.Q(P)[0][2],q,H
if __name__=='__main__':
    for tau in (.65,.5,.3):
        g=G2(tau); S,P,Y,q,H=g.predict((1.5,1.5,1.)); print("RES tau",tau,"distinct c0:",sorted({(o[0][1],o[0][2]) for o in S}),"| V-period of eta on two lines",np.round(Y,5),"| Q11-Q12 = %.4f, Q11+Q12 = %.4f => Q11 %.4f Q12 %.4f"%(q,2*np.pi/tau,(q+2*np.pi/tau)/2,(2*np.pi/tau-q)/2),"| H on three lines",np.round(H,5),"=> step of z1-z2 for N->N+2:",np.round([4*x%1 for x in H],4),flush=True)
