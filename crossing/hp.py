"""K^{-1}(b,w) in ball arithmetic by shooting column to column (one free parameter per black column)."""
import numpy as np,json,sys
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,ctx
from fock import *
from aztec import P,C
def solve(q):
    k,n,m=q; f=F(*P[k]); ctx.prec=30*n+400; ph=(acb(2*m)/7).exp_pi_i(); i0=n; rs=sorted({r for _,r in C}); nc=n+len(rs)
    M,W,B=K(f,n); M=M.tocsr(); wj=[round(2*n*(1-r)) for r in rs]; Z=acb(0)
    def k_(i,j,si,sj):
        v=acb(float(M[W[i,j],B[i+si,j+sj]]))
        if min(i,i+si)==i0 and (2*j+sj)/2<n+.5: v=v*(ph if si>0 else ph.conjugate())
        return v
    prev=None; top=[]
    for i in range(0,2*n+1,2):
        cur=[]; 
        if i<2*n: r0=np.array([Z]*nc,dtype=object); r0[i//2]=acb(1); cur.append(r0)
        else: rows=[]
        for l,j in enumerate(range(2,2*n+1,2)):
            v=np.array([Z]*nc,dtype=object)
            if i==0 and j in wj: v[n+wj.index(j)]=acb(1)     # stored as x = H*params + inhom
            if prev is not None: v=v-prev[l]*k_(i,j,-1,-1)-prev[l+1]*k_(i,j,-1,1)
            if i<2*n: cur.append((v-cur[l]*k_(i,j,1,-1))*(1/k_(i,j,1,1)))
            else: rows.append(v)
        if i<2*n: top.append(cur[-1]); prev=cur
    A=acb_mat([list(r[:n]) for r in rows]); R=acb_mat([[-x for x in r[n:]] for r in rows]); X=A.solve(R)
    out=[]
    for p,r in C:
        c=rs.index(r); t=top[round(n*p)-1]; s=t[n+c]
        for a in range(n): s=s+t[a]*X[a,c]
        assert s.rel_accuracy_bits()>60,(k,n,m,p,r,s.rel_accuracy_bits()); out.append(s.str(30,radius=False) if 0 else (s.real.mid(),s.imag.mid()))
    return [(str(a.str(40,radius=False)),str(b.str(40,radius=False))) for a,b in out]
if __name__=='__main__':
    Q=json.load(open('prereg_aztec.json')); ns=(32,64,96,160)
    J=[(k,n,m) for n in ns for k in P for m in range(4)]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(solve,J)))
    ctx.prec=130; V={}
    for k in P:
        for a,c in enumerate(C):
            x=[]
            for n in ns:
                z=[acb(arb(R[k,n,m][a][0]),arb(R[k,n,m][a][1])) for m in range(4)]; x.append(max(float(abs(z[m]/z[0]-1)) for m in (1,2,3)))
            q=Q[k]['%g %g'%c]; print(k,c,"direct" if q['direct'] else "bubble","pred %.5f"%q['rate'],"meas",' '.join('%.5f'%((np.log(x[i]/x[i+1])-.5*np.log(ns[i+1]/ns[i]))/(ns[i+1]-ns[i])) for i in range(3)),"vals",' '.join('%.2e'%y for y in x),flush=True)
