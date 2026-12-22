import numpy as np,subprocess,re
from fastpmf import pmf
from notchpt import s_of
from kcurve import data
w=lambda x:(x+.5)%1-.5; wh,wv=np.load('hexw4.npy'); t=data(2,.7)['tau'].imag; F=[]
for N,k in ((54,39),(162,117)):
    p=pmf(wh,wv,N,N,N,N-3,N-3,ends=[N+j+(3 if j>=N-k else 0) for j in range(N)]); f='sc2/n_hexw4_N%d_k%03d_d3.log'%(N,k); np.savetxt(f,np.c_[np.arange(243),p]); F.append(f)
o=subprocess.run(['python3','deconv_new.py','hexw4']+F,capture_output=True,text=True).stdout
for m in re.findall(r'N(\d+)_k(\d+)_d3\.log roll \d+ fourier res (\S+) e (\S+)',o):
    N,k=int(m[0]),int(m[1]); print("hexw4 d3 N",N,"diff %+.5f"%w(float(m[3])+.38092-(N-54)/2-3*(s_of(1-k/N,t)[0]/2-5/12)),m[2])
