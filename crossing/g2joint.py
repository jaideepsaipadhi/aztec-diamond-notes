"""One common offset eps(n) in z for all dent pairs (2 real unknowns, 20 complex data), against the law of the undented diamond."""
import numpy as np,pickle,itertools
from g2test import *
from scipy.optimize import least_squares
V=pickle.load(open('g2data.pkl','rb')); f=F2(**PAR,L=LV); ctx.prec=130; c=lambda t:acb(arb(t[0]),arb(t[1])); ph=2*np.pi*np.array(Q)/7
def Gv(z): return np.array([G2(z,q) for q in Q])
Yi=np.linalg.inv(f.Y)
def G2(z,q): v=f.k+z; e=-np.pi*np.einsum('ai,ij,aj->a',v,Yi,v); w=np.exp(e-e.max()); return (w*np.exp(1j*f.k@(2*np.pi*np.array(q)/7))).sum()/w.sum()
S=[f.A(crit(f,p,r)[1])-f.A(crit(f,p,r)[0]) for p,r in D[1:]]
for n in (32,48,64,80,96):
    R=[np.array([complex(c(V[n,q][i])/c(V[n,(0,0)][i])) for q in Q]).conj() for i in range(1,5)]; z=-f.t+n*(f.Aab[2]-f.Aab[1]); z=(z+.5)%1-.5
    def res(e,full=False):
        base=Gv(z+e); o=[]
        for r,s in zip(R,S):
            m=Gv(z+s+e)/base; k=min(itertools.product((-2,-1,0,1,2),repeat=2),key=lambda k:abs(m*np.exp(1j*ph@np.array(k))-r).max()); o.append(m*np.exp(1j*ph@np.array(k))-r)
        o=np.array(o); return abs(o).max(1) if full else np.r_[o.real.ravel(),o.imag.ravel()]
    best=min((least_squares(res,e0) for e0 in itertools.product((-.3,-.15,0,.15,.3),repeat=2)),key=lambda o:o.cost)
    print("n",n,"z",np.round(z,3),"misfit per pair, eps=0:",np.round(res(np.zeros(2),True),3),"| eps",np.round(best.x,4),"misfit:",np.round(res(best.x,True),4))
