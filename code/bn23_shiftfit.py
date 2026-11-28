import numpy as np, itertools
from scipy.optimize import minimize
ImB=np.load('bn23_theory.npy')[0]; Q=np.linalg.inv(ImB); PTS=np.array(list(itertools.product(range(-4,5),repeat=2)))
def fitZ(Z,perm=(1,0)):
    R=np.round((Z-np.median(Z,1,keepdims=True))/4).astype(int)[list(perm)]
    u,c=np.unique(R.T,axis=0,return_counts=True)
    def nll(e):
        d=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum(); tab={tuple(p):wi for p,wi in zip(PTS,w)}
        return -sum(cc*np.log(max(tab.get(tuple(uu),1e-300),1e-300)) for uu,cc in zip(u,c))
    return min((minimize(nll,[a,b],method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-5)) for a in (0,.5) for b in (0,.5)),key=lambda r:r.fun).x%1
diag2bn={(1,-1):(1,0),(2,-2):(2,0),(1,1):(0,1),(2,0):(1,1),(3,-1):(2,1)}
out={}
for ex,bn in diag2bn.items():
    Ts=[]
    for n in (96,102):
        e0=fitZ(np.load(f'bn23al_Z_n{n}_0_0.npy')); e1=fitZ(np.load(f'bn23al_Z_n{n}_{ex[0]}_{ex[1]}.npy'))
        Ts.append((e1-e0)%1)
    Ts=np.array(Ts); z=np.exp(2j*np.pi*Ts); m=np.angle(z.mean(0))/(2*np.pi)%1
    out[bn]=(m,Ts); print('BN shift',bn,'T(96)',np.round(Ts[0],4),'T(102)',np.round(Ts[1],4),'mean',np.round(m,4))
np.save('bn23_T.npy',np.array([[*k,*v[0]] for k,v in out.items()]))
