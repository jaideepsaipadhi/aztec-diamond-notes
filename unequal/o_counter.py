from hex_order import *
import numpy as np
tau=float(__import__('sys').argv[1])
best=None
for d1 in np.linspace(-.08,.08,17):
    for d2 in np.linspace(-.08,.08,17):
        a=(1,1+d1,1+d2); sc,cnt,w,bad=test(a,tau,M=90)
        if sc==6 and cnt>0 and (best is None or w<best[0]): best=(w,a,cnt,bad)
        if sc==6 and bad: print("FAIL",tau,np.round(a,4),"gas points",cnt,"bad",bad,"worst %.3e"%w,flush=True)
print("tau",tau,"best (worst margin, a, points, bad):",best)
