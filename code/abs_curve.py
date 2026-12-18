import numpy as np, pickle
from bn_frame import bn_K
from gen_curve import Curve, complement, true_holes, unbounded_reps, abel_infinity_map
al,be,ga=np.load('bn23_t20_weights.npy'); k,l=2,3
kf=lambda z,w: bn_K(z,w,al,be,ga,k,l)
cv=Curve(None,None,k,l,kfun=kf)
holes=true_holes(cv,complement(cv,rlim=7.0,n=161,nth=541)[0])
B,_,_=cv.period_matrix(holes)
sides,reps=unbounded_reps(cv); unb=[(float(np.arctan2(x[1],x[0])),x) for _,x in reps]
L,im=abel_infinity_map(cv,holes,(holes,unb))
print("holes",holes); print("ImB",B.imag.round(4)); print("L",L.round(4)); print("unb angles",[round(a,3) for a,_ in unb])
pickle.dump(dict(holes=holes,B=B,unb=unb,L=L),open('abs_curve.pkl','wb'))
