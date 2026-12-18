"""Second, independent genus-2 BN-generic model (k=2, l=3) for a blind re-run of the fit-free shift formula."""
import numpy as np, pickle
from bn_frame import bn_K, sampler_weights
from gen_curve import Curve, complement, true_holes, unbounded_reps, abel_infinity_map
rng=np.random.default_rng(2026); k,l=2,3
for t in range(60):
    al=np.exp(rng.normal(0,.7,(k,l))); be=np.exp(rng.normal(0,.7,(k,l))); ga=np.exp(rng.normal(0,.7,(k,l)))
    kf=lambda z,w: bn_K(z,w,al,be,ga,k,l); cv=Curve(None,None,k,l,kfun=kf)
    try:
        holes=true_holes(cv,complement(cv,rlim=7.0,n=161,nth=541)[0]); sides,reps=unbounded_reps(cv)
    except Exception: continue
    if cv.g==2 and len(holes)==2 and sum(len(s['taus']) for s in sides)==10: print("draw",t); break
B,_,_=cv.period_matrix(holes); unb=[(float(np.arctan2(x[1],x[0])),x) for _,x in reps]
L,_=abel_infinity_map(cv,holes,(holes,unb))
print("ImB",B.imag.round(4)); print("angles",[round(a,3) for a,_ in unb]); print("sides",[(s['n'],np.round(s['taus'],3)) for s in sides])
WU,WV=sampler_weights(al,be,ga,k,l)
pickle.dump(dict(al=al,be=be,ga=ga,holes=holes,B=B,L=L,unb=unb,sides=sides,WU=WU,WV=WV),open('g2b.pkl','wb'))
