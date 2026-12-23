"""The comparison left open in the Lemma: g + (d_b+d_w) X > 0 for NEAR pairs with d0<=d<=1/2, tau<=1/2."""
import numpy as np
from hexinv import Hx,AL,s_
from ineq import ser
for tau in (.1,.2,.3,.4,.5):
    h=Hx(tau,0.); r=np.exp(-2*np.pi/3/tau); d0=4*r/(1-r)**2; X=-ser(tau,.5)[1]; m=9; le=lambda a:np.log(abs(h.E(0.,a))); u=np.linspace(1/6+1e-5,.5-1e-5,20001)
    for db in np.linspace(d0,.5,12):
        for dw in np.linspace(d0,.5,12): m=min(m,((-dw*le(u-1/6)-db*le(u-.5)+(db+dw)*le(u-5/6)).min()+(db+dw)*X)/(db+dw))
    print("RESULT tau",tau,"min (g+(d_b+d_w)X)/(d_b+d_w) = %.3f"%m)
