"""Centred hexagon with sides l=(l1,l2,l3): A=B=((l2+l3)/2,(l1+l3)/2,(l1+l2)/2). log|R| is odd under u->u+1 on the inner oval.
gap g(l) = 2*min of the positive local maxima if there are six sign changes, else <=0. Threshold = double zero."""
from blind import *
def F0(h,l,u): A=[(l[1]+l[2])/2,(l[0]+l[2])/2,(l[0]+l[1])/2]; return sum(A[k]*np.log(abs(h.Eh(p[k],u)/h.Eh(q[k],u))) for k in range(3))
def info(h,l,n=6000):
    u=(np.arange(n)+.37)*2/n+1j*h.tau/2; F=F0(h,l,u); sc=int((F*np.roll(F,1)<0).sum()); mx=(F>np.roll(F,1))&(F>np.roll(F,-1)); return sc,2*F[mx].min()
def rc(h,dirn):
    lo,hi=0.,.999 if min(dirn)<0 else 3.
    if info(h,[1+hi*x for x in dirn])[0]==6: return np.inf
    for _ in range(30): m=(lo+hi)/2; lo,hi=(m,hi) if info(h,[1+m*x for x in dirn])[0]==6 else (lo,m)
    return lo
if __name__=='__main__':
    for tau in (.15,.3,.45,.6,.8,1.):
        h=Hx(tau,0.); print("RES tau",tau,"largest rho: sides (1,1,1+rho) %.4f  (1,1,1-rho) %.4f"%(rc(h,(0,0,1)),rc(h,(0,0,-1))),"| e^{-pi tau} %.4f"%np.exp(-np.pi*tau),flush=True)
    for tau in (.3,.45):
        h=Hx(tau,0.)
        for l in ((1,1,1),(1,1,1.25),(1,1,1.5),(1,1,2),(1,1,.5),(1,1,3),(1.5,1.5,1),(1,1.5,2)): print("RES tau",tau,l,"sign changes %d gap %.4f"%info(h,l))
