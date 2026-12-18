"""BN labels -> tentacle indices, from the block structure of bn_K at z=0, w=0, w=inf (index 1 <-> j or i = 0)."""
import numpy as np, pickle, itertools
def labels_g1(pk):
    d=pickle.load(open(pk,'rb')); al,be,ga=d['al'],d['be'],d['ga']; k=l=2
    wq=[np.prod([ga[j][i] for j in range(k)])/np.prod([al[j][i] for j in range(k)]) for i in range(l)]
    zp0=[np.prod([ga[j][i] for i in range(l)]) for j in range(k)]
    zpi=[np.prod(al[j])/np.prod(be[j]) for j in range(k)]
    q01 = 7 if abs(wq[0])>abs(wq[1]) else 0           # left tentacles: 7 upper, 0 lower
    p0k = 2 if abs(zp0[1])>abs(zp0[0]) else 1          # down: 1 left (small |z|), 2 right
    pi1 = 5 if abs(zpi[0])>abs(zpi[1]) else 6          # up: 5 right (large |z|), 6 left
    return pi1,q01,p0k,d
for pk,emeas,uD in (('g1.pkl',0.5495,{5:0.55232,6:0.46625}),('g1b.pkl',0.1340,{5:0.88255,6:0.76917})):
    pi1,q01,p0k,d=labels_g1(pk); L=d['L']; myu=lambda e:(-L@e)[0]; E=lambda *kk: sum(np.eye(8)[i] for i in kk)
    V=myu(2*E(7,0)-2*E(1,2))
    for Dl in (0,.5):
        e=(24*V+Dl-uD[pi1]+myu(E(q01)-E(p0k)))%1
        print(pk,"labels p∞1,q01,p0k =",(pi1,q01,p0k),"Δ",Dl,"pred %.4f meas %.4f"%(e,emeas))
