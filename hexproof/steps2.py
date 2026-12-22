"""(d) twisted error matrix, (e) telescoped trace on the cut (m,-m,0), (f) condition for the weights."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from hexinv import AL,Hx,region
from hp_hex import HP,kmat,approx,ctx,arb,acb,acb_mat
eps=(1e-3,0,-1e-3); chart=lambda b:int(np.argmin([b[k]+eps[k] for k in range(3)])); cch=lambda w:int(np.argmax([w[k]+eps[k] for k in range(3)]))
def d(a):
    tau,N,l,l0=a; ctx.prec=400; h=HP(tau,.1); B,W=region(N); K=kmat(h,N,B,W); P=approx(h,N,B,W,[(0,0,0)],l); out={}
    for sg in (1,-1):
        A=np.zeros((len(W),len(W)))
        for j in range(3):          # column chart j: ray between row chart j (lift Q+1) and the row chart with lift Q-1/3
            lo={0:2,1:0,2:1}[j]; f=(sg*arb(l)).exp(); Kl=acb_mat(K); cb=[chart(b) for b in B]
            for i,w in enumerate(W):
                nb=[tuple(w[k]+(k!=m) for k in range(3)) for m in range(3)]; cs={chart(b) for b in nb}
                if j in cs and lo in cs:
                    for q in range(len(B)):
                        if cb[q]==lo and B[q] in nb: Kl[i,q]=Kl[i,q]*f
            cols=[c for c in range(len(W)) if cch(W[c])==j]; E=Kl*acb_mat([[P[r,c] for c in cols] for r in range(len(B))])
            for i in range(len(W)):
                for q,c in enumerate(cols): A[i,c]=abs(complex(E[i,q].mid())-(i==c))
        t=[]
        for lo_,hi in ((0,2),(2,4),(4,99)):
            I=[c for c in range(len(W)) if lo_<=max(W[c])<hi]; t.append(A[:,I].max())
        out[sg]=t
    return out
def e(a):
    tau,t,N,l,R=a; ctx.prec=500; h=HP(tau,t); s=0
    for m in range(R,N):
        w=(m,-m-1,0); b=(m+1,-m,0); dt=lambda n:sum((x*y for x,y in zip(n,h.al)),arb(0)); f=(m+1,-m-1,0); g=(m,-m,0)
        s+=h.E(h.al[0],h.al[1])/(h.th(h.t+dt(f))*h.th(h.t+dt(g)))*approx(h,N,[b],[w],[(0,0,0)],l)[0,0]
    z=-h.t+arb(N)/2; z=z-round(float(z)); mean=lambda: sum(k*(arb(l)*k-2*h.pi*(k+z)*(k+z)/h.tau).exp() for k in range(-14,15))/h.Th(acb(z),l)
    return complex(s.mid()).real,complex(mean().mid()).real
if __name__=='__main__':
    print("(f) min over v of 2(l(1/2)-l(1/6)) on Re u=1/3, against |X| = l(1/3)-l(0) at i tau/2")
    for tau in (.05,.1,.2,.3,.45,.6,1.,1.4):
        h=Hx(tau,0.); v=1j*np.linspace(0,tau/2,4001)[1:]; L=lambda x,v:np.log(abs(h.E(0.,x+v))); print("  tau",tau,"%.4f > %.4f"%((2*(L(.5,v)-L(1/6,v))).min(),(L(1/3,v)-L(0.,v))[-1]))
    with ProcessPoolExecutor(2) as ex:
        J=[(tau,N,l,0) for tau in (.3,.45) for N in (5,7) for l in (0.,.5)]
        print("(d) max |K_l P_l - 1| by column distance max(w) in [0,2),[2,4),[4,..); both twist signs")
        for j,o in zip(J,ex.map(d,J)): print("  tau",j[0],"N",j[1],"l",j[2],{s:["%.0e"%x for x in y] for s,y in o.items()},flush=True)
        print("(e) S_R(N,l) -+ <k>: must be constant mod 1 in N")
        for tau,t in ((.3,.1),(.45,.37)):
            for l in (0.,.5,1.):
                J=[(tau,t,N,l,2) for N in range(4,13)]; r=list(ex.map(e,J))
                for sg in (1,-1): print("  tau",tau,"t",t,"l",l,"sign",sg,' '.join("%.8f"%((x+sg*m)%1) for x,m in r),flush=True)
