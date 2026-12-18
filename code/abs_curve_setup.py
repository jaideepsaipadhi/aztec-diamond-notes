import numpy as np, pickle
from bn_frame import bn_K
from gen_curve import Curve, _aper
al,be,ga=np.load('bn23_t20_weights.npy'); k,l=2,3
kf=lambda z,w: bn_K(z,w,al,be,ga,k,l)
cv=Curve(None,None,k,l,kfun=kf)
d=pickle.load(open('abs_curve.pkl','rb')); holes=d['holes']; L=d['L']
ints=cv.interior
OA=np.array([_aper(cv,h,ints) for h in holes]); OAinv=np.linalg.inv(OA)
