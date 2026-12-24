# Hexagon, one angle per family (1/6,1/2,5/6), double cover, inner oval of length 2. For x in the gas region (6 critical points on the oval):
# is every local minimum of F_x below every local maximum? Regular and irregular hexagons, all satisfying (S) (F has 6 sign changes).
import numpy as np
def logth(u,tau,y):   # log|theta_1(u+iy)|
    s=0; 
    for k in range(14): s=s+(-1)**k*2*np.exp(-np.pi*tau*(k+.5)**2)*np.sin((2*k+1)*np.pi*(u+1j*y))
    return np.log(abs(s))
N=1200; u=(np.arange(2*N)+.37)/N   # offset: F vanishes at grid points otherwise
def E(p,tau): return logth(u-p,tau,tau/2)          # inner oval of C/(Z+i tau Z); on the cover the angles are p and p+1
def E2(p,tau):  # prime form on C/(2Z+i tau Z): theta_1((u-p)/2 | tau/2)
    s=0; w=(u-p+1j*tau/2)/2
    for k in range(14): s=s+(-1)**k*2*np.exp(-np.pi*tau/2*(k+.5)**2)*np.sin((2*k+1)*np.pi*w)
    return np.log(abs(s))
ang=(1/6,1/2,5/6)
def test(a,tau,M=70):
    P=[E2(p,tau) for p in ang]; Q=[E2(p+1,tau) for p in ang]          # poles/zeros at p and p+1: F(u+1)=-F(u)
    F=sum(s*ai*(p-q) for ai,p,q,s in zip(a,P,Q,(1,-1,1)))
    L=[E(p,tau) for p in ang]; l1=L[0]-L[2]; l2=L[1]-L[2]
    sc=int((np.sign(F)!=np.sign(np.roll(F,1))).sum()); 
    if sc!=6: return sc,0,None,None
    r=2*max(a); g=np.linspace(-r,r,M); worst=9; cnt=0; bad=0
    for x in g:
        for y in g:
            G=F+x*l1+y*l2; d=np.roll(G,-1)-G; up=(np.roll(d,1)>0)&(d<=0); dn=(np.roll(d,1)<0)&(d>=0)
            if up.sum()==3 and dn.sum()==3: cnt+=1; m=G[up].min()-G[dn].max(); worst=min(worst,m); bad+=m<0
    return sc,cnt,worst,bad
if __name__=='__main__':
    for tau in (.3,.5,.8):
        for a in ((1,1,1),(1,1,.8),(1,.8,.7),(1,1.3,.8),(1,.6,.6),(1,1,.5),(1,.9,.85),(1,.95,.7),(1,1.1,.9)):
            sc,cnt,w,bad=test(a,tau); print("tau",tau,"a",a,"sign changes",sc,"| gas points",cnt,"| min(max)-max(min) smallest",None if w is None else "%.2e"%w,"| points where the order fails",bad,flush=True)
