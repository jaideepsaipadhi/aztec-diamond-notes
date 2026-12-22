import numpy as np
from hexinv import *
h=Hx(.3,.1)
for N in (6,9):
    B,W=region(N); K=Kmat(h,N,B,W); E=K@build(h,N,B,W)-np.eye(len(W)); I=np.argsort(-abs(E).ravel())[:14]; print("N",N)
    for k in I: r,c=divmod(k,len(W)); print("   row",W[r],"col",W[c],"E %.4f%+.4fi"%(E[r,c].real,E[r,c].imag))
    w=np.array(W); rad=abs(w).max(1); 
    for R in range(0,N+1): 
        m=(rad>=R); print("   rows and cols with max|n|>=%d: max|E| %.1e"%(R,abs(E[m][:,m]).max()),end=';')
    print()
