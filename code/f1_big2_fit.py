import sys; sys.path.insert(0,'.')
import numpy as np, f1_big_fit as B
for fn in ('big2_c0.txt','big2_c6.txt'):
    D=np.loadtxt(fn); r,b=B.fit(D); print(fn,"Δ locked: rms %.5f (smooth %.4f) e0 %s scale %.3f"%(r.fun,b,(r.x[:2]%1).round(3),r.x[-1]))
    r,b=B.fit(D,False); print("   Δ free: rms %.5f Δ %s scale %.3f"%(r.fun,r.x[2:4].round(5),r.x[-1]))
