import numpy as np,subprocess,re,json
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
P=json.load(open('prereg_notch.json')); w=lambda x:(x+.5)%1-.5; N=108; X=105
def job(q):
    W,k,d=q; wh,wv=np.load(W+'.npy'); p=pmf(wh,wv,N,N,N,X,X,ends=[N+j+(d if j>=N-k else 0) for j in range(N)])
    f='sc2/n_%s_N%d_k%03d_d%d.log'%(W,N,k,d); np.savetxt(f,np.c_[np.arange(243),p]); return f,p.min()
def base(s):
    wh,wv=np.load('kc_4.0.npy'); p=pmf(wh,wv,*s,51,51); np.savetxt('f_kc_4.0_%d_%d_%d.log'%s,np.c_[np.arange(243),p])
if __name__=='__main__':
    Q=[('kc_4.0',k,1) for k in (12,30,54,78,96)]+[('kc_4.0',30,2),('kc_4.0',78,3)]+[('hexw4',k,d) for k,d in ((30,2),(54,2),(78,2),(30,3),(78,3))]
    with ProcessPoolExecutor(2) as ex: list(ex.map(base,[(54,54,54),(54,54,55),(55,54,54)])); F=list(ex.map(job,Q))
    print("min prob %.1e"%min(f[1] for f in F))
    for W,e0 in (('kc_4.0',-.37465),('hexw4',-.38092)):
        o=subprocess.run(['python3','deconv_new.py',W]+[f[0] for f in F if W in f[0]],capture_output=True,text=True).stdout; print(o.splitlines()[0])
        for m in re.findall(r'k(\d+)_d(\d)\.log roll \d+ fourier res (\S+) e (\S+)',o):
            key=f"{W} N108 k{int(m[0])} d{m[1]}"; de=w(float(m[3])-e0-27); print(key,"pred %+.5f meas %+.5f diff %+.5f resid %s"%(P[key],de,w(de-P[key]),m[2]))
