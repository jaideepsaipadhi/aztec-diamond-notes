import numpy as np,json,sys
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,ctx
import fock
from genus2 import *
LV=8; CT=((.24,.44),(.57,.725)); D=[(1/8,1/8),(1/2,1/2),(3/8,5/8),(5/8,5/8),(3/4,1/2)]; Q=[(1,0),(0,1),(1,1),(1,-1),(2,1)]
def G(f,z,q): ph=2*np.pi*np.array(q)/7; Yi=np.linalg.inv(f.Y); z=(z+.5)%1-.5; v=f.k+z; w=np.exp(-np.pi*np.einsum('ai,ij,aj->a',v,Yi,v)); return (w*np.exp(1j*f.k@ph)).sum()/w.sum()
def pred(f,p,r,n):
    sb,sw=crit(f,p,r); z=-f.t+n*(f.Aab[2]-f.Aab[1]); sh=0*z if order(f,sb)<order(f,sw) else f.A(sw)-f.A(sb); return [G(f,z+sh,q)/G(f,z,q) for q in Q]
def solve(a):
    n,q=a; f=F2(**PAR,L=LV); ctx.prec=26*n+400; M,W,B=fock.K(Kf(f),n); M=M.tocsr(); rs=sorted({r for _,r in D}); nc=n+len(rs); wj=[round(2*n*(1-r)) for r in rs]; Z=acb(0)
    cuts=[(2*round(X*n),2*n*(1-Y)+.5,(acb(2*m)/7).exp_pi_i()) for (X,Y),m in zip(CT,q) if m]
    def k_(i,j,si,sj):
        v=acb(float(M[W[i,j],B[i+si,j+sj]]))
        for i0,j0,ph in cuts:
            if min(i,i+si)==i0 and (2*j+sj)/2<j0: v=v*(ph if si>0 else ph.conjugate())
        return v
    prev=None; top=[]
    for i in range(0,2*n+1,2):
        cur=[]
        if i<2*n: r0=np.array([Z]*nc,dtype=object); r0[i//2]=acb(1); cur.append(r0)
        else: rows=[]
        for l,j in enumerate(range(2,2*n+1,2)):
            v=np.array([Z]*nc,dtype=object)
            if i==0 and j in wj: v[n+wj.index(j)]=acb(1)
            if prev is not None: v=v-prev[l]*k_(i,j,-1,-1)-prev[l+1]*k_(i,j,-1,1)
            if i<2*n: cur.append((v-cur[l]*k_(i,j,1,-1))*(1/k_(i,j,1,1)))
            else: rows.append(v)
        if i<2*n: top.append(cur[-1]); prev=cur
    X=acb_mat([list(r[:n]) for r in rows]).solve(acb_mat([[-x for x in r[n:]] for r in rows])); out=[]
    for p,r in D:
        c=rs.index(r); t=top[round(n*p)-1]; s=t[n+c]
        for a_ in range(n): s=s+t[a_]*X[a_,c]
        assert s.rel_accuracy_bits()>60; out.append((s.real.str(40,radius=False),s.imag.str(40,radius=False)))
    return out
if __name__=='__main__':
    f=F2(**PAR,L=LV)
    if sys.argv[1]=='pre':
        rng=np.random.default_rng(0); S=lambda z,x,y: f.th(z+f.A(y)-f.A(x))/(f.th(z)*f.Er(x,y)); er=0
        for _ in range(12): z=rng.random(2); x,y,sb,sw=rng.uniform(-3,3,4); l=S(z,x,y)-S(z,x,sw)*S(z,sb,y)/S(z,sb,sw); q=S(z+f.A(sw)-f.A(sb),x,y)*f.Er(x,sb)/f.Er(x,sw)*f.Er(y,sw)/f.Er(y,sb); er=max(er,abs(l-q)/(abs(l)+abs(q)))
        print("Fay err %.1e"%er); o={'%g %g n%d'%(p,r,n):[round(float(abs(x)),4) for x in pred(f,p,r,n)] for p,r in D for n in (32,64,128)}; json.dump(o,open('prereg_genus2.json','w'),indent=0); [print(k,v) for k,v in o.items() if 'n64' in k]
    else:
        ns=tuple(map(int,sys.argv[2:])); J=[(n,q) for n in ns for q in [(0,0)]+Q]
        with ProcessPoolExecutor(2) as ex: V=dict(zip(J,ex.map(solve,J)))
        ctx.prec=130; c=lambda t:acb(arb(t[0]),arb(t[1])); lev=[]
        R={(n,i):np.array([complex(c(V[n,q][i])/c(V[n,(0,0)][i])) for q in Q]) for n in ns for i in range(len(D))}
        ph=2*np.pi*np.array(Q)/7; import itertools
        for i,(p,r) in enumerate(D):
            print("p,r",p,r)
            for n in ns:
                g=np.array(pred(f,p,r,n)); best=min((abs(R[n,i]-np.exp(1j*ph@np.array(m))*h).max(),s,m) for s,h in ((1,g),(-1,g.conj())) for m in itertools.product((-1,0,1),repeat=2))
                print("  n %3d |R| meas"%n,' '.join('%.3f'%abs(x) for x in R[n,i]),"pred",' '.join('%.3f'%abs(x) for x in g),"| complex misfit %.4f sign %d m %s"%best,"| misfit if no shift %.3f"%abs(R[n,i]-1).max(),flush=True)
