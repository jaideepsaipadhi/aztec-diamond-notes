"""Absolute Abel images (base p∞,1 = tentacle 8) of the KO divisors of all 6 white (row deletion) and
6 black (column deletion) vertices of the genus-2 fundamental domain."""
import numpy as np, pickle
from abs_curve_setup import cv, holes, kf
from abs_abel import newton_z
from abs_one import abel_from
from gen_curve import oval_divisor_images
N=512
def point(jh,pos):
    phis,r1,r2,sz,sw=cv.oval(holes[jh],N); p=int(np.floor(pos))%N; f=pos-np.floor(pos); q=(p+1)%N
    z=sz*np.exp(r1[p]*(1-f)+r1[q]*f); w=sw*np.exp(r2[p]*(1-f)+r2[q]*f); return newton_z(complex(z),complex(w)),complex(w)
res={}
for col,K in (('w',kf),('b',lambda z,w: kf(z,w).T)):
    _,info=oval_divisor_images(cv,holes,K,list(range(6)),N=N)
    for v in range(6):
        tot=np.zeros(2); ok=True
        for jh,pos,_ in info[v]:
            r=abel_from(8,point(jh,pos),need=1)
            if not len(r): ok=False; break
            tot+=r[0]
        res[(col,v)]=tot%1 if ok else None; print(col,v,None if not ok else (tot%1).round(4),flush=True)
pickle.dump(res,open('abs_allv.pkl','wb'))
