"""REGISTERED before the run. Test 2: larger fixed tilts l = +-10, +-20, +-30 (mean label shifts about .4, .8, 1.2 at tau=.5).
Prediction (exact discrete Gaussian up to e^{-cN} for heights up to delta_0 N, i.e. the hexagon analogue of the shuffling theorem):
|R_{N+2}-R_N| still decays exponentially, by a factor >= 30 from N=16 to N=36, for l=10 and 20. For l=30 allowed to start later (needs N >~ l/lambda_0)."""
import sys; sys.argv=['x']
from hexfix import *
ls=[10.,-10.,20.,-20.,30.,-30.]; c=cth(t,tau); R={}
for N in range(16,39,2):
    G,s=runfix(N,ls); R[N]=np.array([g-LG(N,l,t)-l*c for l,g in zip(ls,G)]); print("N",N,"positive",s,"R",np.round(R[N],5),flush=True)
for N in range(16,37,2): print("N",N,"|R_{N+2}-R_N| for l=+-10,+-20,+-30:",' '.join('%.2e'%v for v in abs(R[N+2]-R[N])))
