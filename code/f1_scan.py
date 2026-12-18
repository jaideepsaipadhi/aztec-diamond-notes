import numpy as np
from bn23_fit import fit
import f1_mean_test as T
ns=T.ns
for perm in ((0,1),(1,0)):
    P=[]
    for n in ns:
        e,_=fit(n,(-1)**n,perm); P.append(T.ptilde(e))
    P=np.array(P)
    if perm==(1,0): P=P[:,::-1]
    for s0 in (1,-1):
        for s1 in (1,-1):
            print(perm,s0,s1, round(T.chi(T.resid6(T.X-P*[s0,s1])),1))
