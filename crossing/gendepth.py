import numpy as np
from fock import *
from hx import lam
from aztec import P
u=np.arange(3000)/3000
def gap(f,X,Y):
    L=lam(f,(X,-Y,1-X,-(1-Y)))(u+.5j*f.T); d=np.sign(np.r_[L[1:],L[0]]-L); k=[i for i in range(3000) if d[i-1]!=d[i]]; mx=[L[i] for i in k if d[i-1]>0]; mn=[L[i] for i in k if d[i-1]<0]; return min(mx)-max(mn) if len(k)==4 else -1
for k in P:
    f=F(*P[k]); g=[(gap(f,X,Y),X,Y) for X in np.linspace(.3,.7,41) for Y in np.linspace(.3,.7,41)]; print(k,"gap at centre %.4f"%gap(f,.5,.5),"max %.4f at (%.2f,%.2f)"%max(g),"exp(-n gap), n=32,64,128:",' '.join('%.3f'%np.exp(-n*gap(f,.5,.5)) for n in (32,64,128)))
