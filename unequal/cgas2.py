"""Accurate values of s(t)=t-c(t) (equal weight of the classes, 300 bits) and their Fourier coefficients in t (period 1/3, odd)."""
import sys,math,numpy as np,subprocess
if len(sys.argv)<4:
    for ta,N,e in ((.3,18,.5),(.3,24,.5),(.4,24,.375),(.4,32,.375),(.5,32,.375),(.5,40,.375)):
        P=[subprocess.Popen([sys.executable,'cgas2.py',str(ta),repr(k/24),str(e),str(N)],stdout=subprocess.PIPE,text=True) for k in (1,2,3)]; v=np.array([float(p.communicate()[0].split()[-1]) for p in P])
        # odd, period 1/3, sampled at t=k/24, k=0..7: sine series sin(6 pi n t)=sin(pi n k/4), n=1,2,3
        M=np.array([[math.sin(math.pi*n*k/4) for n in (1,2,3)] for k in (1,2,3)]); b=np.linalg.solve(M,v); print("RES tau",ta,"N",N,"s(k/24)",v,"b1,b2,b3",b,"b_n/(tau e^{-3 pi n tau})",[round(b[n-1]/(ta*math.exp(-3*math.pi*n*ta)),6) for n in (1,2,3)],flush=True)
    sys.exit()
import macro4 as M4; from macro4 import *
N=int(ARGS[3]); mean,_,s=runm(N,[0.]); d=np.arange(-60,61)-N/2; w=np.exp(-2*math.pi/tau*((d+t)**2)); mu=(d*w).sum()/w.sum(); print("%.10f"%(t-mean+mu))
