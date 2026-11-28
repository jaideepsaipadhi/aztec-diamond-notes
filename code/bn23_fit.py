import numpy as np, itertools
from scipy.optimize import minimize
ImB=np.load('bn23_theory.npy')[0]; Q=np.linalg.inv(ImB)
PTS=np.array(list(itertools.product(range(-4,5),repeat=2)))
def fit(n, sigma=1, perm=(0,1)):
    Z=np.load(f'bn23_Z_n{n}.npy')*sigma
    R=np.round((Z-np.median(Z,1,keepdims=True))/4).astype(int)[list(perm)]
    u,c=np.unique(R.T,axis=0,return_counts=True)
    def nll(e):
        d=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum()
        tab={tuple(p):wi for p,wi in zip(PTS,w)}
        return -sum(cc*np.log(max(tab.get(tuple(uu),1e-300),1e-300)) for uu,cc in zip(u,c))
    best=min((minimize(nll,[a,b],method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-5)) for a in (0,.5) for b in (0,.5)),key=lambda r:r.fun)
    return best.x%1, best.fun
if __name__=='__main__':
    for perm in ((0,1),(1,0)):
        tot=0; rows=[]
        for n in range(90,102):
            e,f=fit(n,(-1)**n,perm); tot+=f; rows.append(e)
        print('perm',perm,'total nll %.1f'%tot)
        for n,e in zip(range(90,102),rows): print('  ',n,n%6,np.round(e,4))
