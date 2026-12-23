"""Constant c(t,tau): mean height of the gas over a window minus the lattice Z-l_1/2 (window eps=.5 or .4, DG mean subtracted)."""
import sys,math,numpy as np,subprocess,os
if len(sys.argv)<4:
    for ta,N,e in ((.3,24,.5),(.4,30,.4),(.5,45,.33333333),(.6,54,.33333333)):
        for t in (.05,.1,1/6-.02,.25,.3): subprocess.run([sys.executable,'cgas.py',str(ta),str(t),str(e),str(N)])
    sys.exit()
import macro3 as M3; from macro3 import *
N=int(ARGS[3]); mean,_,s=runq(N,[0.]); d=np.arange(-60,61)-N/2; w=np.exp(-2*math.pi/tau*((d+t)**2)); mu=(d*w).sum()/w.sum(); c=mean-mu
print("RES tau %.2f t %.5f N %d c %.7f  s=t-c %.7f  s/sin(6 pi t) %.6f"%(tau,t,N,c,t-c,(t-c)/math.sin(6*math.pi*t)),flush=True)
