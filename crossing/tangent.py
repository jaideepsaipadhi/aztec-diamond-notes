"""Is s_b = s_w the same as: the segment b-w is tangent to the arctic curve?  s_b=s_w=u means the line {X: dLam_X(u)=0} passes through b and w, i.e. (tangent-line map of the arctic curve) tangency.
Check in the genus-0 limit T large: uniform weights, inscribed circle."""
import numpy as np
from fock import *
from aztec import rate
f=F(6.,(0.,.25,.5,.75),.1)
for p in (.1,.2,.3,.4):
    lo,hi=.01,.95
    for _ in range(40):
        m=(lo+hi)/2; R=rate(f,p,m); lo,hi=(m,hi) if R['direct'] else (lo,m)
    # tangency of segment (p,0)-(0,r) to circle centre 1/2 radius 1/2: |p/2+r/2-pr|... 
    d=lambda r: abs(r*.5+p*.5-p*r)/np.hypot(p,r)-.5
    from scipy.optimize import brentq
    print("p",p,"crossing r %.4f  tangency r %.4f"%(m,brentq(d,.001,.999)))
