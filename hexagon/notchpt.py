"""Critical point s(eta) on the unbounded oval for the boundary point (right side, height c+eta*a), regular hexagon, Kuijlaars class."""
import numpy as np
from scipy.optimize import brentq
def s_of(eta,t):
    M=range(-12,13); P=np.pi
    g=lambda u: sum(P/np.sin(P*(u+1j*m*t)) for m in M).real
    h=lambda u: sum(P/np.tan(P*(u+1j*m*t)) for m in M).real
    f=lambda u: 3*(-g(u-1/6)+g(u-1/2)-g(u-5/6))-3*(h(u-1/2)-h(u-1/6))+eta*3*(h(u-5/6)-h(u-1/6))
    lo,hi=1/6+1e-9,5/6-1e-9; mid=.5
    xs=np.linspace(lo,hi,4002); v=np.array([f(x) for x in xs]); z=np.where(np.sign(v[:-1])!=np.sign(v[1:]))[0]
    return [brentq(f,xs[i],xs[i+1]) for i in z]
