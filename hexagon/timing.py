import time, numpy as np, sys
from hex_lgv import mean_occ
rng=np.random.default_rng(5); wh=np.exp(rng.normal(0,.8,(3,3))); wv=np.exp(rng.normal(0,.8,(3,3)))
np.save('hexw.npy',np.array([wh,wv]))
for N in (24,36):
    t=time.time(); s=mean_occ(N,N,N,wh,wv,lambda X,Y: 1 if X==N else 0); print(N, time.time()-t, s.mid())
