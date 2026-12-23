"""General sides near the threshold: the loop of steepest ascent of F from th (upper half: from the inner to the outer oval), and D = det(1+M), W_1, min over j<=3 of W_j on it."""
import sys; sys.path.insert(0,'../hexproof')
import numpy as np
from hexinv import Hx,AL,s_
from pinch import crit
import pinch3 as P3
def loop(h,a,n=4000):
    th=crit(a,h.tau)[0]; f=lambda u:sum(s_[k]*a[k]*(np.log(abs(h.Eh(AL[k],u)))-np.log(abs(h.Eh(AL[k]+1,u)))) for k in range(3)); u=th+1j*(h.tau/2-1e-3); e=1e-5; U=[th+1j*h.tau/2,u]; ds=.002*h.tau
    for _ in range(n):
        g=(f(u+e)-f(u-e))/(2*e)+1j*(f(u+1j*e)-f(u-1j*e))/(2*e); u=u+ds*g/abs(g); U.append(u)
        q=np.array([1/6,3/2,5/6]); d=abs((u.real-q+1)%2-1+1j*u.imag)
        if d.min()<.01 or u.imag<.002: return np.array(U),int(d.argmin())+1,d.min(),f(np.array(U)),th
    return np.array(U),0,9,f(np.array(U)),th
for tau,a in ((.4,(12,10,8)),(.4,(24,20,16)),(.4,(30,21,20)),(.3,(24,16,15)),(.3,(26,17,16)),(.5,(30,23,22)),(.3,(14,12,9)),(.4,(18,16,12))):
    h=Hx(tau,.2); U,q,d,lv,th=loop(h,a); w=P3.W(a,tau).real; print("tau",tau,"a",a,"F(th) %.2f"%crit(a,tau)[1],"| ascent from th = %.3f ends at q_%d (distance %.3f), Re u in [%.3f, %.3f], F increasing along it: %s"%(th,q,d,U.real.min(),U.real.max(),bool((np.diff(lv)>-1e-9).all())),"| W_1..3 %s"%np.array2string(w[1:4],precision=2),flush=True)
