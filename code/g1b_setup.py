"""Generic genus-1 BN model (k=l=2) for calibrating the absolute-shift conventions."""
import numpy as np, pickle, sys
from bn_frame import bn_K, sampler_weights
from gen_curve import Curve, complement, true_holes, unbounded_reps, abel_infinity_map, _aper
rng=np.random.default_rng(12); k,l=2,2
for t in range(50):
    al=np.exp(rng.normal(0,.6,(k,l))); be=np.exp(rng.normal(0,.6,(k,l))); ga=np.exp(rng.normal(0,.6,(k,l)))
    kf=lambda z,w: bn_K(z,w,al,be,ga,k,l)
    cv=Curve(None,None,k,l,kfun=kf)
    try:
        holes=true_holes(cv,complement(cv,rlim=7.0,n=161,nth=541)[0])
        sides,reps=unbounded_reps(cv)
    except Exception as e: continue
    nt=sum(len(s['taus']) for s in sides)
    if cv.g==1 and len(holes)==1 and nt==8:
        print("draw",t,"genus",cv.g,"tentacles",nt); break
B,_,_=cv.period_matrix(holes); unb=[(float(np.arctan2(x[1],x[0])),x) for _,x in reps]
L,im=abel_infinity_map(cv,holes,(holes,unb))
print("ImB",B.imag,"L",L.round(4),"angles",[round(a,3) for a,_ in unb]); print("sides",sides)
WU,WV=sampler_weights(al,be,ga,k,l); WU=np.tile(WU,(3,3)); WV=np.tile(WV,(3,3))
pickle.dump(dict(al=al,be=be,ga=ga,holes=holes,B=B,L=L,unb=unb,sides=sides,WU=WU,WV=WV),open('g1b.pkl','wb'))
