import sys; sys.path.insert(0,'.'); import numpy as np
from hexinv import Hx,AL,s_
qq=[AL[0],AL[1]+1,AL[2]]; pp=[AL[0]+1,AL[1],AL[2]+1]
for tau in (0.8,1.6):
    h=Hx(tau,0.); V=(np.arange(1,2000))*tau/2000
    F=lambda x,a: sum(s_[k]*np.log(np.abs(h.Eh(AL[k],a+1j*V)/h.Eh(AL[k]+1,a+1j*V)))+x[k]*np.log(np.abs(h.E(AL[k],a+1j*V))) for k in range(3))
    print(tau,[round(min(F((-s,-s,2*s),qq[i]).min() for i in (0,1))-max(F((-s,-s,2*s),pp[i]).max() for i in (0,1)),4) for s in (0,.25,.5)])
