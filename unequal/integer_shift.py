"""Rotation by 90 degrees: law of the central height at t is the mirror image of that at -t (about the value for uniform weights); continuity in t: mean of (h - c(t) - DG mean with k+t, t REAL in [-1,1]) must be 0 without integer jumps if c(t) winds."""
from aztec_macro import *
def mu(n,b,t): k=np.arange(-40,41)+(0 if n%4 in (1,2) else .5); w=np.exp(-math.pi/b*(k+t)**2); return (k*w).sum()/w.sum()
for b,n in ((.3,30),(.3,31)):
    u=run(n,0,b,5,[],uniform=True)[0]; m={t:run(n,t,b,5,[])[0]-u for t in (-1.2,-.8,-.4,-.2,0.,.2,.4,.8,1.2)}
    print("b",b,"n",n,"| antisymmetry m(t)+m(-t): %.1e"%max(abs(m[t]+m[-t]) for t in m),"| mean - (t-s(t)) - DG mean for real t:"," ".join("%g:%.1e"%(t,m[t]-(t-sfun(t,b))-mu(n,b,t)) for t in m))
