from hex_order import *
import numpy as np, sys
tau=float(sys.argv[1])
res=[]
for ang_ in np.linspace(0,2*np.pi,24,endpoint=False):
    for r in np.linspace(.06,.2,8):
        d1,d2=r*np.cos(ang_),r*np.sin(ang_); a=(1,1+d1,1+d2); sc,cnt,w,bad=test(a,tau,M=80)
        if sc==6 and cnt>0: res.append((w,bad,round(ang_,2),round(r,3),cnt))
res.sort(); print("tau",tau,"worst 5 (margin, bad points, angle, r, gas points):",res[:5])
