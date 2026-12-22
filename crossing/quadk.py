"""Theorem D without Laplace. Claim: det K_phi^-1(b_i,w_j) ~ (common factor) * I(phi)/G-normalisation, I(phi)= integral over vertical contours through s_b,s_w of  prod f_i(zeta_i) prod g_j(eta_j) *
 [sum_k e^{i phi k} exp(-pi(k+z+sum eta-sum zeta)^2/T)] * Cauchy(zeta,eta).  R_phi = (I(phi)/I(0)) / (G(z,phi)).  Remaining error should be exponentially small (contours + depth of the test face)."""
import numpy as np,itertools,pickle,os
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,ctx
import hp
from fock import *
from shift import G
S=[((1/2,3/4),(1/2,5/8)),((3/8,5/8),(5/8,3/4)),((5/8,3/4),(3/8,1/2)),((1/2,),(1/2,)),((3/8,),(5/8,)),((5/8,),(5/8,)),((3/4,),(1/2,))]
hp.P.clear(); hp.P.update({'deep':(.35,(0.,.2,.45,.8),.13),'sym':(.5,(0.,.25,.5,.75),.1)}); hp.C[:]=list(itertools.product(sorted({p for a,_ in S for p in a}),sorted({r for _,b in S for r in b}))); ns=(32,64,128); ph=2*np.pi*np.arange(1,4)/7
def quad(f,s,n,Nn):
    k=len(s[0]); A=(f.a,f.b,f.g,f.b2); bs=[(round(2*n*p)-1,2*n+1) for p in s[0]]; ws=[(0,round(2*n*(1-r))) for r in s[1]]; z=(-f.t+n*(f.g-f.b))%1; nodes=[]; vals=[]
    for v,isb in [(b,1) for b in bs]+[(w,0) for w in ws]:
        e=f.ex(*v,n); sg=-1 if isb else 1; F_=lambda u:sg*sum(q*np.log(np.abs(f.E(x,u))) for x,q in zip(A,e) if q); u=np.linspace(*((f.a+1e-3,f.g-1e-3) if isb else (f.b2-1+1e-3,f.b-1e-3)),16001); c=u[F_(u).argmin()]; h=1e-3; d2=(F_(c+h)-2*F_(c)+F_(c-h))/h**2
        wd=min(6.5/np.sqrt(d2),f.T/2); y=(np.arange(Nn)+.5)/Nn*2*wd-wd; p=c+1j*y; w_=np.ones(Nn,complex)
        for x,q in zip(A,e):
            if q: w_=w_*(f.E(x,p)/f.E(x,c))**(sg*q)
        w_=w_*(f.th(-f.t+p-f.d(*v)) if isb else f.th(f.t+p+f.d(*v))); nodes.append(p); vals.append(w_)
    N=2*k; g=np.meshgrid(*nodes,indexing='ij'); W=1
    for i in range(N): W=W*vals[i].reshape([-1 if a==i else 1 for a in range(N)])
    for i in range(k):
        for j in range(k): W=W/f.E(g[i],g[k+j])
        for j in range(i): W=W*f.E(g[i],g[j])*f.E(g[k+j],g[k+i])
    u=z+sum(g[k:])-sum(g[:k]); I=[]
    for a in np.r_[0,ph]: th=sum(np.exp(1j*a*q-np.pi*(q+u)**2/f.T) for q in range(-7,8)); I.append((W*th).sum())
    return np.array([I[m]/I[0]/G(z,ph[m-1],f.T) for m in (1,2,3)])
if __name__=='__main__':
    J=[(k,n,m) for n in ns for k in hp.P for m in range(4)]; fn='/tmp/quadk.pkl'
    if os.path.exists(fn): V=pickle.load(open(fn,'rb'))
    else:
        with ProcessPoolExecutor(2) as ex: V=dict(zip(J,ex.map(hp.solve,J)))
        pickle.dump(V,open(fn,'wb'))
    c=lambda q:acb(arb(q[0]),arb(q[1]))
    for k in hp.P:
        f=F(*hp.P[k])
        for s in S:
            o=[]; chk=0
            for n in ns:
                ctx.prec=250; D=[acb_mat([[c(V[k,n,m][hp.C.index((p,r))]) for r in s[1]] for p in s[0]]).det() for m in range(4)]; R=np.array([complex(D[m]/D[0]) for m in (1,2,3)]).conj(); m1=quad(f,s,n,24 if len(s[0])==2 else 200); m2=quad(f,s,n,20 if len(s[0])==2 else 150); chk=max(chk,abs(m1-m2).max()); o.append(min(abs(m1*np.exp(1j*ph*q)-R).max() for q in range(-4,5)))
            print(k,s,"misfit",' '.join('%.1e'%x for x in o),"(quadrature check %.0e)"%chk,flush=True)
