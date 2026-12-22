import numpy as np,subprocess,re
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
from notchpt import s_of
from kcurve import data
wh,wv=np.load('hexw4.npy'); N=54; t=data(2,.7)['tau'].imag; w=lambda x:(x+.5)%1-.5
def job(k):
    p=pmf(wh,wv,N,N,N,51,51,ends=[N+j+(1 if j>=N-k else 0) for j in range(N)]); f='sc2/notch4_k%02d_d1.log'%k; np.savetxt(f,np.c_[np.arange(243),p]); return f,p.min()
ks=list(range(3,54,3))+[28,29]
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,ks))
    print("min prob",min(f[1] for f in F))
    o=subprocess.run(['python3','deconv_new.py','hexw4']+[f[0] for f in F],capture_output=True,text=True).stdout
    R={int(m[0]):(w(float(m[2])+.38092),m[1]) for m in re.findall(r'k(\d+)_d1\.log roll \d+ fourier res (\S+) e (\S+)',o)}
    for k in sorted(R): 
        s=s_of(1-k/N,t); print("k %2d  de %+.5f  resid %s  s %s  de-s/2 %.5f  de-s %.5f"%(k,R[k][0],R[k][1],np.round(s,5),w(R[k][0]-s[0]/2),w(R[k][0]-s[0])))
