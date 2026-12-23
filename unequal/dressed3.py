"""dressed2.py in 60-digit arithmetic (python-flint). Theta functions as series; K^{-1} from hexdd (double-double)."""
import sys,time; sys.path.insert(0,'../hexproof')
import numpy as np
from flint import arb,acb,acb_mat,ctx
ctx.dps=60
from hexinv import AL,Hx,s_
from hexdd import Hex
from pinch import crit
pi=arb.pi(); A6=[arb(1)/6,arb(1)/2,arb(5)/6]; PP=[A6[0]+1,A6[1],A6[2]+1]; QQ=[A6[0],A6[1]+1,A6[2]]; I=acb(0,1)
class H:
    def __init__(s,tau,t):
        s.tau=arb(tau); s.t=arb(t); s.q=(-pi*s.tau).exp(); s.qh=(-pi*s.tau/2).exp(); K=range(18); f=lambda q:[(-1)**k*2*q**((arb(k)+arb(1)/2)**2) for k in K]
        s.c,s.ch=f(s.q),f(s.qh); s.d=sum(c*(2*k+1)*pi for k,c in enumerate(s.c)); s.dh=sum(c*(2*k+1)*pi/2 for k,c in enumerate(s.ch))
    def ser(s,c,y): e=(I*y).exp(); ei=1/e; e2,ei2=e*e,ei*ei; r=acb(0); 
    def E(s,x,u): y=pi*(u-x); return sum((c*((2*k+1)*y).sin() for k,c in enumerate(s.c[:12])),acb(0))/s.d
    def Eh(s,x,u): y=pi*(u-x)/2; return sum((c*((2*k+1)*y).sin() for k,c in enumerate(s.ch[:16])),acb(0))/s.dh
    def th(s,v): return 1+2*sum((s.q**(k*k)*(2*pi*k*v).cos() for k in range(1,12)),acb(0))
    def Th(s,v): return sum(((-2*pi*(k+v)**2/s.tau).exp() for k in range(-9,10)),acb(0))
def cols(tau,t,a,w,bs,anc,sigmas=(0,1,-1),M=128,r=.07,n=72,shift=.15):
    h=H(tau,t); w=tuple(w); zh=-h.t+sum((PP[k]-QQ[k])*a[k] for k in range(3))/2; zh-=round(float(zh)); d=lambda m:sum(A6[k]*int(m[k]) for k in range(3))
    ph=[arb(r)*(2*pi*I*(arb(2*k+1)/(2*M))).exp() for k in range(M)]; R=lambda u:np.prod([(h.Eh(A6[k],u)/h.Eh(A6[k]+1,u))**(int(s_[k])*int(a[k])) for k in range(3)])
    j=int(np.argmax(np.array(w)-anc)); Q=QQ[j]; Hs=[Q+p for p in ph]; mk=lambda us:[[h.E(A6[k],u) for k in range(3)] for u in us]
    EH=mk(Hs); FW=acb_mat(M,1,[h.th(h.t+Hs[x]+d(w))*R(Hs[x])*np.prod([EH[x][k]**int(w[k]) for k in range(3)])*ph[x]/M for x in range(M)])
    Tz=h.Th(zh); S0=lambda Z,E_:acb_mat(len(Z),len(E_),[h.Th(zh+(e-z)/2)/Tz/h.Eh(z,e) for z in Z for e in E_])
    th=arb(float(crit(a,tau)[0]+shift)); u=[th+I*h.tau*(arb(2*k+1)/(2*n)) for k in range(n)]; u1=[x+1 for x in u]; mu=[R(x+1)/R(x)*h.tau/(2*pi*n) for x in u]; Suu=S0(u,u1); SuH=S0(u,Hs)*FW; res={s:[None]*len(bs) for s in sigmas}; sol={}
    for sg in sigmas:
        if sg: Mx=acb_mat(n,n,[ (1 if x==y else 0)+sg*Suu[x,y]*mu[y] for x in range(n) for y in range(n)]); v=Mx.solve(SuH); sol[sg]=acb_mat(n,1,[sg*mu[x]*v[x,0] for x in range(n)])
    D=None
    for i in range(3):
        rows=[k for k,b in enumerate(bs) if int(np.argmin(np.array(b)-anc))==i]
        if not rows: continue
        if i==j: c0=Q+1; sgn=-1
        else:
            c0=PP[i]
            while float(c0)>float(Q)+1: c0-=2
            while float(c0)<float(Q)-1: c0+=2
            sgn=1 if float(c0)>float(Q) else -1
        Z=[c0+p for p in ph]; EZ=mk(Z); Ri=[1/R(z) for z in Z]; V0=S0(Z,Hs)*FW; Vc={sg:S0(Z,u1)*sol[sg] for sg in sigmas if sg}
        dw=d(w); dbs={}
        for k in rows:
            b=bs[k]; db=d(b); key=sum(int(b[m])*(2*m+1) for m in range(3))
            if key not in dbs: dbs[key]=[h.th(-h.t+z-db)*p/M for z,p in zip(Z,ph)]
            f=[dbs[key][x]*Ri[x]*np.prod([EZ[x][m]**(-int(b[m])) for m in range(3)]) for x in range(M)]; e=[w[m]-b[m] for m in range(3)]; one=acb(0)
            if i!=j and e[i]<0 and e[j]<0: one=sum((dbs[key][x]*h.th(h.t+Z[x]+dw)*np.prod([EZ[x][m]**int(e[m]) for m in range(3)]) for x in range(M)),acb(0))
            for sg in sigmas: res[sg][k]=float((sgn*(one+sum((f[x]*(V0[x,0]-(Vc[sg][x,0] if sg else 0)) for x in range(M)),acb(0)))).real)
    return {s:np.array(v,float) for s,v in res.items()}
DS=lambda a:sorted({max(2,a[1]//2),max(2,a[1]//3)})
if __name__=="__main__":
    tau=float(sys.argv[1]); t=.23
    for A in sys.argv[2:]:
        a=tuple(int(x) for x in A.split(',')); T0=time.time(); X=Hex(Hx(tau,t),a); w=(0,-1,0); B=[tuple(int(v) for v in b) for b in X.B]; far=[b for b in B if max(map(abs,b))<=4]+[b for b in B if max(map(abs,b))>4][::7]; g=X.solve([w],[(b,0) for b in far]); th=crit(a,tau); out=[]
        for D in DS(a):
          for anc in ((-D,D,0),(D,-D,0)):
              P=cols(tau,t,a,w,far,np.array(anc)); e=[]
              for s in (0,1,-1): e.append(abs(P[s]-g).max()/abs(g).max())
              out.append(e)
        out=np.array(out).min(0); print("RES tau",tau,"a",a,"F(th) %.2f"%th[1],"| plain %.1e dressed %.1e wrong sign %.1e"%tuple(out),"| %.0fs"%(time.time()-T0),flush=True)
