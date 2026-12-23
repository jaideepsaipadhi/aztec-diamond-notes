"""Checks for the proofs that replace van Horssen-Kuijlaars Theorem 3.3 and the description of the frozen components.
1 F_x(R)=F_x(R+1) on the inner oval at Re R=0,1/3,2/3; number of extrema on the inner oval >=4. 2 l=log|E(0,u)| is concave on (0,1), so A,B>0. 3 frozen points: the arc (p_m,q_n) carrying the two real critical points has m=argmin x, n=argmax x; no frozen point on a tie line."""
import numpy as np
from hexinv import Hx,AL,s_
from levels_liq import p_,q_,cval
rng=np.random.default_rng(4)
for tau in (.3,.6,1.,2.):
    h=Hx(tau,.1); n=3000; th=(np.arange(n)+.3717)*2/n; R=lambda u:sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u))) for k in range(3)); LL=lambda u:np.array([np.log(abs(h.E(AL[k],u))) for k in range(3)])
    uo=th+1j*tau/2; Ro,Lo=R(uo),LL(uo); Ra,La=R(th),LL(th); pr=np.array([0,1/3,2/3])+1j*tau/2; e1=max(abs(R(pr)).max(),abs(LL(pr)-LL(pr+1)).max()); y=np.linspace(.002,.998,999); l=np.log(abs(h.E(0,y))); conc=np.diff(l,2).max()
    cnt={}; lab=[0,0]; cl={}; 
    def ext(F): d=np.sign(np.roll(F,-1)-F); return np.where(d!=np.roll(d,1))[0]
    for it in range(4000):
        x=rng.uniform(-1,1,3); x[2]=-x[0]-x[1]
        if it%8==0: x[1]=x[0]; x[2]=-2*x[0]
        if abs(x[2])>1: continue
        no=len(ext(Ro+x@Lo)); cnt[no]=cnt.get(no,0)+1; E=ext(Ra+x@La); E=[k for k in E if min(abs((th[k]-v+1)%2-1) for v in p_+q_)>3/n]
        if len(E)>=2:
            tie=it%8==0; c=(np.angle(np.exp(1j*np.pi*th[E]).sum())/np.pi)%2; m=min(range(3),key=lambda m:abs((c-p_[m]+1)%2-1)); q=min(range(3),key=lambda m:abs((c-q_[m]+1)%2-1)); ok=(m==np.argmin(x) and q==np.argmax(x)); lab[0]+=ok; lab[1]+=1
            if tie: cl['frozen on tie line']=cl.get('frozen on tie line',0)+1
    print("RES tau",tau,"antipodal %.0e"%e1,"| max second difference of l %.1e (<0)"%conc,"| extrema on inner oval",dict(sorted(cnt.items())),"| frozen points %d, label right %d"%(lab[1],lab[0]),cl,flush=True)
