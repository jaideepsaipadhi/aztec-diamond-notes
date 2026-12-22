"""PREDICTION (before the crossing, s_w < s_b): the discrete Gaussian P(k) ~ exp(-pi (k+z)^2/T), z = -t + n(g-B1), becomes z' = z + s_w - s_b.  Local gas noise cancels in
R_phi = K_phi^{-1}(b,w)/K_0^{-1}(b,w) = e^{i m phi} G(z',phi)/G(z,phi), G(z,phi) = sum_k exp(-pi(k+z)^2/T + i phi k)/sum_k exp(-pi(k+z)^2/T).
|R_phi| has no free choice at all; the phase has one global sign and one integer m."""
import numpy as np,json,sys
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,ctx
import hp
from fock import *
from aztec import P,C,rate
def G(z,ph,T): k=np.arange(-30,31); w=np.exp(-np.pi*(k+z%1)**2/T); return (w*np.exp(1j*ph*k)).sum()/w.sum()
def predict(k,p,r,n=0):
    f=F(*P[k]); R=rate(f,p,r); z=-f.t+n*(f.g-f.b); return R,[G(z+R['sw']-R['sb'],2*np.pi*m/7,f.T)/G(z,2*np.pi*m/7,f.T) for m in (1,2,3)]
if __name__=='__main__':
    U=[(k,c) for k in P for c in C if not rate(F(*P[k]),*c)['direct']]
    if sys.argv[1]=='pre':
        o={}
        for k,c in U: R,g=predict(k,*c); o['%s %g %g'%(k,*c)]=dict(shift=round(R['sw']-R['sb'],4),absR=[round(abs(x),5) for x in g]); print(k,c,o['%s %g %g'%(k,*c)])
        json.dump(o,open('prereg_shift.json','w'),indent=0)
    else:
        ns=(32,64,128); J=[(k,n,m) for n in ns for k in P for m in range(4)]
        with ProcessPoolExecutor(2) as ex: S=dict(zip(J,ex.map(hp.solve,J)))
        ctx.prec=130
        for k,c in U:
            a=C.index(c); _,g=predict(k,*c); print(k,c,"pred |R|",' '.join('%.4f'%abs(x) for x in g))
            for n in ns:
                z=[acb(arb(S[k,n,m][a][0]),arb(S[k,n,m][a][1])) for m in range(4)]; r=np.array([complex(z[m]/z[0]) for m in (1,2,3)]); ph=2*np.pi*np.arange(1,4)/7
                best=min((max(abs(r-np.exp(1j*mm*ph)*(np.array(g) if s>0 else np.conj(g)))),s,mm) for s in (1,-1) for mm in range(-3,4))
                print("    n %3d |R| %s  complex misfit %.4f sign %d m %d"%(n,' '.join('%.4f'%abs(x) for x in r),*best),flush=True)
