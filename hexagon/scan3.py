import numpy as np
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
wh,wv=np.load('hexw4.npy'); K=243
def job(s):
    a,b,c=s; X=((b+c)//2-4+1)//3*3; Y=((a+c)//2-4+1)//3*3; p=pmf(wh,wv,a,b,c,X,Y)
    np.savetxt('sc2/hexw4_%d_%d_%d.log'%s,np.c_[np.arange(K),p])
    # circular: E exp(2 pi i S/81): insensitive to the integer (facet) part, purely local fluctuation
    r=[abs(np.sum(p*np.exp(2j*np.pi*j*np.arange(K)/81))) for j in (1,)][0]
    return s,-2*np.log(r)*(81/2/np.pi)**2
for n in (54,108):
    S=[(n,n,n+d*n//54) for d in (-36,-30,-24,-18,-12,0,6,9,10,12,15,18,24)]
    with ProcessPoolExecutor(2) as ex: R=list(ex.map(job,S))
    print(n,"  ".join("%+d:%.2f"%((s[2]-n)*54//n,v) for s,v in R),flush=True)
