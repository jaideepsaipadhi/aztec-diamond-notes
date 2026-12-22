import numpy as np,time
from concurrent.futures import ProcessPoolExecutor
from fock import *
from ref4 import solve
from ref3pos import pos
par2=(.5,(0.,.25,.5,.75),.1)
rng=np.random.default_rng(3); L=[]
while len(L)<4:
    a=np.sort(rng.random(4)); a-=a[0]
    if min(np.diff(np.r_[a,1]))>.08: L.append((rng.uniform(.25,.8),tuple(a),.1))
CS=[(L[3],(.78,.58),(.46,.30)),(L[3],(.78,.58),(.46,.26)),(par2,(.82,.50),(.50,.18)),(par2,(.58,.50),(.50,.42))]
def job(a):
    (par,X1,X2),n=a; f=F(*par); x=(2*round(X1[0]*n)+1,2*round((1-X1[1])*n)+1); y=(2*round(X2[0]*n),2*round((1-X2[1])*n)); u=np.arange(4000)/4000+.5j*f.T; A=(f.a,f.b,f.g,f.b2)
    L=lambda v: sum(e*np.log(abs(f.E(q,u))) for q,e in zip(A,f.ex(*v,n))); L1,L2=L(x),L(y); mx=[L1[i] for i in pos(L1)[0]]; mn=[L2[i] for i in pos(L2)[1]]
    return solve(par,n,y,[x])[x],max(mn)-min(mx),(L2-L1).min()
if __name__=='__main__':
    ns=(50,100,200); T=[(c,n) for n in ns for c in CS]
    with ProcessPoolExecutor(2) as ex: R=list(ex.map(job,T))
    for i,c in enumerate(CS):
        r=[R[k*len(CS)+i] for k in range(3)]; print("(b)" if i<3 else "(a) control",c[1],c[2],"log|K|-arc:",' '.join('%.2f'%(q[0]-q[1]) for q in r)," log|K|-loop:",' '.join('%.2f'%(q[0]-q[2]) for q in r),"  [loop-arc:",' '.join('%.2f'%(q[2]-q[1]) for q in r),"]",flush=True)
