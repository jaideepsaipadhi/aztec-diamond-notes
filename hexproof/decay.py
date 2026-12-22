import numpy as np
from concurrent.futures import ProcessPoolExecutor
from moved import *
def gapc(tau):      # centre of the hexagon: action on the inner oval of the double cover (length 2): min of maxima - max of minima
    h=Hx(tau,0.); u=np.arange(6000)/3000+.5j*tau; L=sum(s_[k]*(np.log(abs(h.Eh(AL[k],u)))-np.log(abs(h.Eh(AL[k]+1,u)))) for k in range(3)); d=np.sign(np.r_[L[1:],L[0]]-L); k=[i for i in range(6000) if d[i-1]!=d[i]]; mx=[L[i] for i in k if d[i-1]>0]; mn=[L[i] for i in k if d[i-1]<0]; return len(k),min(mx)-max(mn)
def job(a):
    tau,N=a; h=Hx(tau,.1); B,W=region(N); K=Kmat(h,N,B,W); G=np.linalg.inv(K); r=min(.09,tau/4); best=(9,)
    for m in range(1,N//2):
        for cs in ([(m,-m,0),(-m,m,0)],[(m,0,-m),(-m,0,m)]):
            P=build2(h,N,B,W,cs,M=110,r=r); e=abs(K@P-np.eye(len(W))).max()
            if e<best[0]: best=(e,cs[0],(abs(P-G).max(0)/abs(G).max(0)).max())
    return best
if __name__=='__main__':
    for tau in (.3,.2,.45): print("tau",tau,"critical points on inner oval %d, gap at centre %.4f"%gapc(tau))
    J=[(tau,N) for tau in (.2,.3,.45) for N in (4,6,8,10,12)]
    with ProcessPoolExecutor(2) as ex:
        for j,o in zip(J,ex.map(job,J)): print("tau",j[0],"N",j[1],"best max|KP-1| %.1e (junctions +-%s)  rel err of P %.1e"%(o[0],o[1],o[2]),flush=True)
