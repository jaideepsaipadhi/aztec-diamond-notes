"""Control for macro4: the same exact means compared with a wrong shift or a wrong scale in the discrete Gaussian (c unchanged)."""
import sys,subprocess
if len(sys.argv)<4:
    for p in ('.3 .1 .5 33','.3 .1 .5 40','.5 .1 .4 45','.5 .1 .4 60'): subprocess.run([sys.executable,'macro_control.py']+p.split())
    sys.exit()
import macro4 as M; from macro4 import *
N=int(ARGS[3]); mean,_,s=runm(N,[0.]); d=np.arange(-80,81)-N/2
def mu(dt,q): w=np.exp(-q*2*math.pi/tau*(d+t+dt)**2); return (d*w).sum()/w.sum()
print("RES tau",tau,"t",t,"N",N,"| mean - formula: right %.1e, shift +.001: %.1e, scale x1.001: %.1e, shift 0 instead of t: %.1e"%tuple(mean-mu(*v)-cth(t,tau) for v in ((0,1),(.001,1),(0,1.001),(-t,1))))
