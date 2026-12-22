"""Referee test 3. Lemma 4: X1,X2 in the gas facet. If the two maxima of Lam_X1 and the two minima of Lam_X2 interlace on A1 then E(X1,X2) <= -max(gap1,gap2)."""
import numpy as np
from fock import *
from aztec import P
from ref1 import facet
def pos(L):
    s=np.sign(np.r_[L[1:],L[0]]-L); k=[i for i in range(len(L)) if s[i-1]!=s[i]]; return [i for i in k if s[i-1]>0],[i for i in k if s[i-1]<0]
rng=np.random.default_rng(5); fs=[('sym .5',F(.5,(0,.25,.5,.75),0)),('sym .3',F(.3,(0,.25,.5,.75),0)),('gen',F(*P['gen']))]
while len(fs)<12:
    a=np.sort(rng.random(4)); a-=a[0]
    if min(np.diff(np.r_[a,1]))>.06: fs.append(('rand%d'%len(fs),F(rng.uniform(.25,.7),tuple(a),0.)))
tot=0
for nm,f in fs:
    O=facet(f,31)
    if len(O)<4: continue
    pp=[pos(o[2]) for o in O]; A=np.array([o[2] for o in O]); viol=inter=pose=0; worst=-9
    for i,o in enumerate(O):
        lo,hi=sorted(pp[i][0]); E=o[3]-np.array([q[4] for q in O])+(A-A[i]).min(1)
        for j,q in enumerate(O):
            il=sum(lo<v<hi for v in pp[j][1])==1; inter+=il; pose+=(E[j]>=0)
            if il: d=E[j]+max(o[4]-o[3],q[4]-q[3]); worst=max(worst,d); viol+=d>1e-9
    print(nm,"pairs",len(O)**2,"interlaced",inter,"E>=0",pose,"| interlaced and E > -max gap:",viol,"max of E+max gap %.1e"%worst,flush=True)
