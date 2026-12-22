"""Is the genus-2 misfit an O(1/n) offset of the shift?  Fit delta in R^2: z' = z + (A(s_w)-A(s_b)) + delta, five complex numbers per case, two real unknowns. Also the sensitivity d R/d delta."""
import numpy as np,sys,pickle,os,itertools
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,ctx
from scipy.optimize import least_squares
from g2test import *
ns=tuple(map(int,sys.argv[1:])); f=F2(**PAR,L=LV); fn='g2data.pkl'; V=pickle.load(open(fn,'rb')) if os.path.exists(fn) else {}
J=[(n,q) for n in ns for q in [(0,0)]+Q if (n,q) not in V]
with ProcessPoolExecutor(2) as ex: V.update(zip(J,ex.map(solve,J)))
pickle.dump(V,open(fn,'wb')); ctx.prec=130; c=lambda t:acb(arb(t[0]),arb(t[1])); ph=2*np.pi*np.array(Q)/7
for i,(p,r) in enumerate(D[1:],1):
    sb,sw=crit(f,p,r); sh=f.A(sw)-f.A(sb); print("p,r",p,r)
    for n in ns:
        R=np.array([complex(c(V[n,q][i])/c(V[n,(0,0)][i])) for q in Q]).conj(); z=-f.t+n*(f.Aab[2]-f.Aab[1]); base=np.array([G(f,z,q) for q in Q])
        # exact lifts: use unreduced z' relative to reduced z so that integer m is a label only
        def model(d,m): return np.array([G(f,z+sh+d,q) for q in Q])/base*np.exp(1j*ph@np.array(m))
        best=None
        for m in itertools.product((-2,-1,0,1,2),repeat=2):
            for d0 in itertools.product((-.06,0,.06),repeat=2):
                if abs(model(np.array(d0),m)-R).max()>1.2: continue
                o=least_squares(lambda d:(lambda v:np.r_[v.real,v.imag])(model(d,m)-R),d0)
                if np.abs(o.x).max()<.2 and (best is None or o.cost<best[0]): best=(o.cost,o.x,m,abs(model(o.x,m)-R).max())
        m0=min((abs(model(np.zeros(2),m)-R).max(),m) for m in itertools.product((-2,-1,0,1,2),repeat=2))
        print("  n %3d misfit %.4f | after offset delta=(%+.4f,%+.4f), n*delta=(%+.2f,%+.2f): misfit %.4f"%(n,m0[0],*best[1],*(n*best[1]),best[3]),flush=True)
