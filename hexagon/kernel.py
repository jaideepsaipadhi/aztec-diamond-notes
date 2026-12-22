import numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
import region as G
CASES={'B':[(6,50),(6,40),(10,46),(20,48),(10,20)],'C':[(6,48),(12,46),(4,40),(30,20)]}
def reg(N,ty,a,b):
    H=G.hexa(N)
    return G.right(G.left(H,N,a,1),N,b,0,1) if ty=='B' else G.left(G.right(H,N,a),N,b,2,1)
def job(q):  # needs only region + weights
    W,N,ty,c=q; wh,wv=np.load(W+'.npy'); R=reg(N,ty,*[None if x is None else x*N//54 for x in c]); W_,B_=R
    if c[0] is not None: U=reg(N,ty,None,None); assert len(U[0]-W_)==1 and len(U[1]-B_)==1 and W_<=U[0] and B_<=U[1]   # exactly alpha, rho removed
    p=G.pmf(G.shift(R),wh,wv,N,N,prec=90*N); return np.array([np.sum(p*np.exp(2j*np.pi*j*np.arange(243)/243)) for j in range(4)])
if __name__=='__main__':
    W=sys.argv[1]
    for N in map(int,sys.argv[2:]):
        Q=[(W,N,ty,(None,None)) for ty in 'BC']+[(W,N,ty,c) for ty in 'BC' for c in CASES[ty]]
        with ProcessPoolExecutor(2) as ex: R=list(ex.map(job,Q))
        U=dict(zip('BC',R[:2]))
        for q,f in zip(Q[2:],R[2:]):
            r=f/U[q[2]]; best=min(max(abs(r[j]*np.exp(-2j*np.pi*j*s/243)-1) for j in (1,2,3)) for s in range(243))
            print(W,"N",N,q[2],q[3],"theta-dependence of K^-1: %.2e"%best,flush=True)
