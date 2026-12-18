"""Absolute Re u(P) from a point at infinity p (tentacle) to a point P on the curve, by numerical
integration of the normalised holomorphic forms along a path in the w-plane (z tracked by Newton)."""
import numpy as np, pickle
from abs_curve_setup import cv, holes, OAinv, ints
def Pz(z,w):
    e=cv.exps; return np.sum(cv.coef*e[:,0]*z**(e[:,0]-1)*w**e[:,1])
def Pv(z,w): return complex(cv.P(z,w))
def newton_z(z,w):
    for _ in range(50):
        dz=Pv(z,w)/Pz(z,w); z-=dz
        if abs(dz)<1e-14*max(1,abs(z)): break
    return z
def integrate(path_w, z_start):
    """path_w: array of complex w values (dense); z continued along. Returns (integral vector, z_end)."""
    z=z_start; tot=np.zeros(len(ints),complex); prev=None
    zs=[]; 
    for w in path_w:
        z=newton_z(z,w); zs.append(z)
    zs=np.array(zs)
    vals=np.array([[-(zz**a)*(ww**b)/(zz*ww*Pz(zz,ww)) for (a,b) in ints] for zz,ww in zip(zs,path_w)])
    dw=np.diff(path_w)
    tot=((vals[1:]+vals[:-1])/2*dw[:,None]).sum(0)
    return tot@OAinv, zs[-1], zs
