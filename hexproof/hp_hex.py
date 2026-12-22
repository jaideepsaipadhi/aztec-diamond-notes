"""High-precision approximate inverse of the hexagon; optional twist l at the central face (cut = faces f_0 + m*(1,-1,0)... not used here)."""
import numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,ctx
from hexinv import region
A_=[(1,6),(1,2),(5,6)]; S_=(-1,1,-1)
class HP:
    def __init__(s,tau,t):
        s.pi=arb.pi(); s.tau=arb(tau); s.t=arb(t); s.al=[arb(p)/q for p,q in A_]; s.q=(-s.pi*s.tau).exp(); s.qh=(-s.pi*s.tau/2).exp(); D=ctx.prec*.7
        s.n1=int((D/(3.14*tau))**.5)+2; s.n2=int((D/(1.57*tau))**.5)+2; s.c1=[(-1)**k*2*s.q**(arb((2*k+1)**2)/4) for k in range(s.n1)]; s.c2=[(-1)**k*2*s.qh**(arb((2*k+1)**2)/4) for k in range(s.n2)]; s.c3=[2*s.q**(k*k) for k in range(1,s.n1)]
        s.d1=sum((c*(2*k+1)*s.pi for k,c in enumerate(s.c1)),arb(0)); s.d2=sum((c*(2*k+1)*s.pi for k,c in enumerate(s.c2)),arb(0))
    def E(s,x,u): return sum((c*((2*k+1)*s.pi*(u-x)).sin() for k,c in enumerate(s.c1)),acb(0))/s.d1
    def Eh(s,x,u): return 2*sum((c*((2*k+1)*s.pi*(u-x)/2).sin() for k,c in enumerate(s.c2)),acb(0))/s.d2
    def th(s,v): return 1+sum((c*(2*(k+1)*s.pi*v).cos() for k,c in enumerate(s.c3)),acb(0))
    def Th(s,v,l=0): return sum(((arb(l)*k-2*s.pi*(k+v)*(k+v)/s.tau).exp() if not isinstance(l,acb) else (l*k-2*s.pi*(k+v)*(k+v)/s.tau).exp() for k in range(-14,15)),acb(0))
def kmat(h,N,B,W):
    ib={b:i for i,b in enumerate(B)}; K=acb_mat(len(W),len(B)); th={}
    def T(f):
        if f not in th: th[f]=h.th(h.t+sum((n*a for n,a in zip(f,h.al)),arb(0)))
        return th[f]
    for r,w in enumerate(W):
        for i,j in ((0,1),(1,2),(2,0)):
            b=list(w); b[i]+=1; b[j]+=1; b=tuple(b)
            if b in ib: f=list(w); f[i]+=1; g=list(w); g[j]+=1; K[r,ib[b]]=h.E(h.al[i],h.al[j])/(T(tuple(f))*T(tuple(g)))
    return K
def tables(h,N,pts):     # logs of prime forms -> powers by exponentials are multivalued-safe since exponents are integers: use direct powers
    return [[h.E(h.al[k],u) for u in pts] for k in range(3)],[[h.Eh(h.al[k],u)/h.Eh(h.al[k]+1,u) for u in pts] for k in range(3)]
def approx(h,N,B,W,cs,l=0,M=64,rad=None):
    rad=rad or .22*float(h.tau); al=h.al; one=arb(1); pts=[acb(2*m+1)/M for m in range(M)]; ph=[arb(rad)*x.exp_pi_i() for x in pts]; du=[x/M for x in ph]; zh=-h.t+arb(N)/2; zh=zh-round(float(zh)); T0=h.Th(acb(zh),l); eps=(1e-3,0,-1e-3); dot=lambda n:sum((a*b for a,b in zip(n,al)),arb(0))
    cen={}
    def data(c):         # c = lift in units of 1/6
        if c not in cen:
            u=[arb(c)/6+x for x in ph]; e,R=tables(h,N,u); RN=[one*1]*M
            RN=[(R[0][m]**(S_[0]*N))*(R[1][m]**(S_[1]*N))*(R[2][m]**(S_[2]*N)) for m in range(M)]; cen[c]=(u,e,RN)
        return cen[c]
    memo={}
    def Fb(c,b):         # theta(-t+z-d(b)) / prod E^n(b)  (without RN)
        if (c,b) not in memo: u,e,_=data(c); d=dot(b); memo[c,b]=[h.th(-h.t+u[m]-d)*(e[0][m]**(-b[0]))*(e[1][m]**(-b[1]))*(e[2][m]**(-b[2])) for m in range(M)]
        return memo[c,b]
    def Fw(c,w):
        if (c,w,1) not in memo: u,e,_=data(c); d=dot(w); memo[c,w,1]=[h.th(h.t+u[m]+d)*(e[0][m]**w[0])*(e[1][m]**w[1])*(e[2][m]**w[2]) for m in range(M)]
        return memo[c,w,1]
    p6=(7,3,11); q6=(1,9,5); P=acb_mat(len(B),len(W)); pick=[max(range(len(cs)),key=lambda m:max(abs(x-y) for x,y in zip(w,cs[m]))) for w in W]; SS={}
    for m0,cc in enumerate(cs):
        ci=[int(np.argmin([b[k]-cc[k]+eps[k] for k in range(3)])) for b in B]; cj=[int(np.argmax([w[k]-cc[k]+eps[k] for k in range(3)])) for w in W]
        for j in range(3):
            cols=[k for k in range(len(W)) if pick[k]==m0 and cj[k]==j]
            if not cols: continue
            Q=q6[j]; uw,_,RQ=data(Q); FW=acb_mat([[x*RQ[m]*du[m] for m,x in enumerate(Fw(Q,W[k]))] for k in cols]).transpose()
            for i in range(3):
                c0=Q+6 if i==j else p6[i]
                while c0>Q+6: c0-=12
                while c0<Q-6: c0+=12
                sg=-1 if i==j else (1 if c0>Q else -1); rows=[k for k in range(len(B)) if ci[k]==i]
                if not rows: continue
                uz,_,RZ=data(c0); FZ=acb_mat([[x/RZ[m]*du[m] for m,x in enumerate(Fb(c0,B[k]))] for k in rows])
                if (c0,Q) not in SS: SS[c0,Q]=acb_mat([[h.Th(zh+(y-z)/2,l)/T0/h.Eh(z,y) for y in uw] for z in uz])
                D=FZ*(SS[c0,Q]*FW)
                if i!=j: G=acb_mat([[x*du[m] for m,x in enumerate(Fb(c0,B[k]))] for k in rows])*acb_mat([Fw(c0,W[k]) for k in cols]).transpose()
                for a,k in enumerate(rows):
                    for q,kk in enumerate(cols):
                        v=D[a,q]
                        if i!=j and W[kk][i]<B[k][i] and W[kk][j]<B[k][j]: v=v+G[a,q]
                        P[k,kk]=v*sg
    return P
def mx(M_): return max(float(abs(M_[i,j].mid()).upper()) for i in range(M_.nrows()) for j in range(M_.ncols()))
def job(a):
    tau,N=a; ctx.prec=400; h=HP(tau,.1); B,W=region(N); K=kmat(h,N,B,W); o=[]; Id=acb_mat([[int(i==j) for j in range(len(W))] for i in range(len(W))])
    for m in ([0] if N<4 else [0]+sorted({max(1,N//4),max(1,N//3)})):
        cs=[(0,0,0)] if m==0 else [(m,-m,0),(-m,m,0)]; E=K*approx(h,N,B,W,cs)-Id; o.append((m,mx(E)))
    return o
if __name__=='__main__':
    J=[(tau,N) for N in map(int,sys.argv[1:]) for tau in (.2,.3,.45)]
    with ProcessPoolExecutor(2) as ex:
        for j,o in zip(J,ex.map(job,J)): print("tau",j[0],"N",j[1]," ".join("junction offset %d: %.1e;"%x for x in o),flush=True)
