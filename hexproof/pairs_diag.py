import numpy as np
from hp_hex import *
from pairs_blind2 import conf2,lift
from twist import edges_cut
from concurrent.futures import ProcessPoolExecutor
def job(a):
    tau,t,N=a; ctx.prec=420; h=HP(tau,t); B,W=region(N); K=kmat(h,N,B,W); out=[]; l=.8; Kl=acb_mat(K); f=arb(l).exp()
    for i,j in edges_cut(W,B): Kl[i,j]=Kl[i,j]*f
    for c,(bs,ws) in conf2(N).items():
        ib=[B.index(b) for b in bs]; R=acb_mat([[int(W[k]==w) for w in ws] for k in range(len(W))]); s=[]
        for M,ll in ((K,0),(Kl,-l)):
            X=M.solve(R); X=np.array([[float(X[i,q].real) for q in range(2)] for i in ib]); P=approx(h,N,bs,ws,[(0,0,0)],ll); P=np.array([[float(P[i,j].real)*np.exp(ll*lift(bs[i],ws[j])) for j in range(2)] for i in range(2)]); s.append((X/P,(X[0,0]*X[1,1])/(X[0,1]*X[1,0]),(P[0,0]*P[1,1])/(P[0,1]*P[1,0])))
        out.append((c,bs,ws,s))
    return out
if __name__=='__main__':
    J=[(.45,.1,5),(.45,.1,8),(.45,.1,9)]
    with ProcessPoolExecutor(2) as ex:
        for j,o in zip(J,ex.map(job,J)):
            print(j)
            for c,bs,ws,s in o:
                for nm,(q,x,p) in zip(("l=0 ","l=.8"),s): print("  ",c,nm,"exact/P entries",np.array2string(q.ravel(),precision=5),"log/l",np.round(np.log(abs(q.ravel()))/.8,3),"| x11x22/x12x21 exact %.8f P %.8f"%(x,p),flush=True)
