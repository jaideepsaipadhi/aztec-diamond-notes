"""Types on the genus 2 cover. lam=F_x(c0), c=F_x(c(x)). Prediction (from a zero count):
 lam>c: at level c- all three p isolated (no other p, no c0); exactly one q isolated at c+ ; first p-merger at c joins the two p next to that q; the next p-merger is at lam.
 lam<c: exactly one p isolated at level c-, all three q isolated at c+.
Also: map of the cells (sign of lam-c, label) by direction and radius."""
import sys,numpy as np
from levels2 import Lev
import collections
def study(S,x):
    cr=S.crit(x)
    if len(cr)!=1: return None
    c=cr[0][0]; F=S.F(x); lam=np.mean([F[0][S.jc,0],F[1][S.jc,0]]); tol=.006; ps=[];qs=[]
    P=[S.flood(F,[S.mark['p',l]],S.tg([l])) for l in range(3)]; Q=[S.flood(-F,[S.mark['q',l]],S.tgq([l])) for l in range(3)]
    ps=[l for l in range(3) if P[l][0]>c-tol]; qs=[l for l in range(3) if -Q[l][0]<c+tol]; return c,lam,ps,qs
if __name__=='__main__':
    rng=np.random.default_rng(1)
    for tau,a in ((.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.))):
        S=Lev(tau,a); bad=0;n=0;close=0; gap=[]; cells=collections.defaultdict(list); viol=0
        while n<90:
            x=rng.uniform(-1,1,2)*np.array(a[:2]); x=np.array([x[0],x[1],-x.sum()])
            if abs(x[2])>a[2]: continue
            r=study(S,x)
            if r is None: continue
            c,lam,ps,qs=r; n+=1
            if abs(lam-c)<.02: close+=1; continue
            if lam>c:
                ok=len(ps)==3 and len(qs)==1
                if ok:
                    k=qs[0]; ij=[l for l in range(3) if l!=k]; F=S.F(x); nb=lambda T:{u:v for u,v in T.items() if v!='c0'}; z=S.flood(F,[S.mark['p',l] for l in ij],nb(S.tg(ij)))[0]; gap.append(abs(z-lam)); m1=S.flood(F,[S.mark['p',ij[0]]],{S.mark['p',ij[1]]:'p'})[0]; ok=abs(m1-c)<.01; viol+=k!=np.argmax(x); cells['-',k].append(x)
            else: ok=len(ps)==1 and len(qs)==3; 
            if lam<c and ok: viol+=ps[0]!=np.argmin(x); cells['+',ps[0]].append(x)
            bad+=not ok
        print("RES tau",tau,"a",a,"liquid points",n,"too close to lam=c:",close,"| type prediction wrong:",bad,"| max |zeta*-lam| %.4f"%max(gap),"| label differs from argmin/argmax:",viol,"| cells",{k:len(v) for k,v in sorted(cells.items())},flush=True)
