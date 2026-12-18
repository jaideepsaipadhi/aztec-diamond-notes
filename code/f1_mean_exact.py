import numpy as np
import f1_mean_test as T
for key in (('f1_orig','f2_orig'),('f1_per','f2_per')):
    Xe=np.array([[np.load(f'f1ad_n{n}.npy',allow_pickle=True).item()[k] for k in key] for n in T.ns])
    S=np.full_like(Xe,0.01)   # nominal scale for p~ error from fitted e (exact means have no noise)
    for lab,Y in (("raw",Xe),("minus ptilde",Xe-T.P),("plus ptilde",Xe+T.P)):
        r=T.resid6(Y); print(key[0],f"{lab:14s} rms resid",np.sqrt((r**2).mean(0)).round(4))
