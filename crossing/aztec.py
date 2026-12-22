"""Corner (i=0, j=2n+1): black dent b=(2np -1.., 2n+1), white dent w=(0, 2n(1-r)).  Actions (per n):
 L_b = p logE(a) + (1-p) logE(g) - logE(B2);   L_w = logE(g) - r logE(B1) - (1-r) logE(B2).
 s_b = max of L_b on (a,g); s_w = min of L_w on (B2-1,B1); direct term iff s_b < s_w; u* = zero of d(L_w-L_b) in (a,B1);
 rate = [L_b(s_b)-L_b(u*)] + [L_w(u*)-L_w(s_w)]."""
import numpy as np,json,sys,scipy.sparse.linalg as sl
from scipy.optimize import brentq
from fock import *
P={'sym':(.5,(0.,.25,.5,.75),.1),'gen':(.6,(0.,.2,.45,.8),.13)}
C=[(1/8,1/8),(1/4,1/8),(1/8,3/8),(1/4,1/4),(3/8,1/4),(1/2,1/8),(1/2,1/2),(3/8,5/8),(5/8,5/8),(3/4,1/2)]
def rate(f,p,r):
    L=lambda u,x: np.log(abs(f.E(x,u)))
    Lb=lambda u:p*L(u,f.a)+(1-p)*L(u,f.g)-L(u,f.b2); Lw=lambda u:L(u,f.g)-r*L(u,f.b)-(1-r)*L(u,f.b2); h=1e-6
    z=lambda F,lo,hi: brentq(lambda u:F(u+h)-F(u-h),lo+1e-4,hi-1e-4)
    sb=z(Lb,f.a,f.g); sw=z(Lw,f.b2-1,f.b); us=z(lambda u:Lw(u)-Lb(u),f.a,f.b); vs=z(lambda u:Lw(u)-Lb(u),f.g,f.b2); H=lambda u:Lw(u)-Lb(u)
    return dict(sb=round(sb,4),sw=round(sw,4),direct=bool(sb<sw),rate=round(Lb(sb)-Lb(us)+Lw(us)-Lw(sw),5) if sb<sw else 0.,H=round(H(us)-H(vs),3))
def dep(f,n,cs):
    N=2*n; i0=n if n%2==0 else n-1; out=[]; R={}
    for k in range(4):
        M,W,B=K(f,n,2*np.pi*k/7,(i0,n+.5)); lu=sl.splu(M.astype(complex))
        for p,r in cs:
            e=np.zeros(len(W),complex); w=(0,round(2*n*(1-r))); b=(round(2*n*p)-1,2*n+1); e[W[w]]=1; R.setdefault((p,r),[]).append(lu.solve(e)[B[b]])
    return [max(abs(np.array(R[c])/R[c][0]-1)) for c in cs]
if __name__=='__main__':
    if sys.argv[1]=='pre':
        Q={k:{'%g %g'%c:rate(F(*v),*c) for c in C} for k,v in P.items()}; json.dump(Q,open('prereg_aztec.json','w'),indent=0)
        for k in Q: [print(k,c,v) for c,v in Q[k].items()]
    else:
        Q=json.load(open('prereg_aztec.json')); ns=(32,64,96,128)
        for k,v in P.items():
            V=np.array([dep(F(*v),n,C) for n in ns])
            for m,c in enumerate(C):
                x=V[:,m]; q=Q[k]['%g %g'%c]; print(k,c,"direct" if q['direct'] else "bubble","pred %.4f"%q['rate'],"meas",' '.join('%.4f'%(np.log(x[i]/x[i+1])/32-.5*np.log(ns[i+1]/ns[i])/32) for i in range(3)),"vals",' '.join('%.1e'%y for y in x),flush=True)
