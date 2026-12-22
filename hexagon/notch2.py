import numpy as np,subprocess,re,sys
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
from notchpt import s_of
from kcurve import data
W,p1,p2,e0=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); N=int(sys.argv[5]); ks=list(map(int,sys.argv[6].split(',')))
wh,wv=np.load(W+'.npy'); t=data(p1,p2)['tau'].imag; w=lambda x:(x+.5)%1-.5; X=(N-3)
def job(k):
    p=pmf(wh,wv,N,N,N,X,X,ends=[N+j+(1 if j>=N-k else 0) for j in range(N)]) if k else pmf(wh,wv,N,N,N,X,X)
    f='sc2/n_%s_N%d_k%03d.log'%(W,N,k); np.savetxt(f,np.c_[np.arange(243),p]); return f,p.min()
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,ks))
    o=subprocess.run(['python3','deconv_new.py',W]+[f[0] for f in F],capture_output=True,text=True).stdout
    per=3*(N-54)//3*.5
    print(W,"N",N,"min prob %.1e"%min(f[1] for f in F))
    for m in re.findall(r'k(\d+)\.log roll \d+ fourier res (\S+) e (\S+)',o):
        k=int(m[0]); d=w(float(m[2])-e0-per); s=s_of(1-k/N,t)[0] if k else 5/6
        print("k/N %.4f k%%3=%d  de %+.5f  s/2-5/12 %+.5f  diff %+.5f resid %s"%(k/N,k%3,d,w(s/2-5/12),w(d-s/2+5/12),m[1]),flush=True)
