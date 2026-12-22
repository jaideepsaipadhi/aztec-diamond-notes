"""Gas-centre criterion (Kuijlaars class): F(x)=Re int omega on the bounded oval of C/(2Z+tau Z) has 6 real zeros on [0,2).
Charges at 1/6,1/2,5/6: -(a+b)/2, +(b+c)/2, -(a+c)/2, opposite on the second sheet => odd Fourier modes, weight 1/(n sinh(pi n t/2))."""
import numpy as np
from scipy.optimize import brentq
def nz(a,b,c,t,M=6000):
    x=np.arange(M)/M*2+1e-5; F=0
    for n in range(1,16,2):
        F=F+sum(r*np.cos(np.pi*n*(x-p)) for r,p in ((-(a+b)/2,1/6),((b+c)/2,1/2),(-(a+c)/2,5/6)))/(n*np.sinh(np.pi*n*t/2))
    return int(np.sum(np.sign(F)!=np.sign(np.roll(F,-1))))
def edge(t,sgn):
    lo,hi=0,53.
    for _ in range(40):
        m=(lo+hi)/2
        if nz(54,54,54+sgn*m,t)>=6: lo=m
        else: hi=m
    return sgn*lo
if __name__=='__main__':
    from kcurve import data
    for n,(p,q) in {'hexw4':(2,.7),'kc_4.0':(4,.5),'kc_1.5':(1.5,.7)}.items():
        t=data(p,q)['tau'].imag; print(n,"Im tau %.4f"%t,"c-54 thresholds: %+.2f %+.2f"%(edge(t,1),edge(t,-1)))
    t=data(2,.7)['tau'].imag
    for s in [(51,54,57),(48,54,57),(48,54,60),(45,54,60),(46,53,61),(45,54,63),(54,54,63),(63,54,54),(54,63,54),(54,54,66)]: print("hexw4",s,"GAS" if nz(*s,t)>=6 else "not gas")
