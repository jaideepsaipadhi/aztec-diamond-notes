import numpy as np, itertools
from scipy.optimize import minimize
from g44_fit import Q, v, PTS, obs
hidx=[3,0,4,2]; ns=[100,102,104,106,108,110,112]
data=[obs(n) for n in ns]
def nll_n(e,u,c):
    d=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum()
    tab={}
    for row,wi in zip(map(tuple,PTS[:,hidx]),w): tab[row]=tab.get(row,0)+wi
    return -sum(cc*np.log(max(tab.get(tuple(uu),1e-300),1e-300)) for uu,cc in zip(u,c))
def total(c0,vel):
    return sum(nll_n(((c0+(n-ns[0])/2*vel)+0.5)%1-0.5,u,c) for n,(u,c) in zip(ns,data))
for name,vel in [] if False else [('v/2',v/2),('v/2+1/2',v/2+.5),('v',v),('-v/2',-v/2),('zero',0*v)]+[('free per-n (reference)',None)]:
    best=None
    for st in itertools.product((0,.5),repeat=3):
        c0=np.zeros(5); c0[[3,0,4]]=st
        r=minimize(lambda x: total(x,vel),c0,method='Nelder-Mead',options=dict(maxiter=3000,xatol=1e-4,fatol=1e-3))
        if best is None or r.fun<best.fun: best=r
    print(name,'-logL %.1f'%best.fun,flush=True)
