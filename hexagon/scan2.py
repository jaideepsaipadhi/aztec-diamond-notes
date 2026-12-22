import subprocess,re,numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
w=lambda x:(x+.5)%1-.5
wh,wv=np.load('hexw4.npy')
base=[(51,54,57),(45,54,63),(54,54,63),(54,54,66),(54,54,45),(54,54,42),(63,54,54),(54,63,54),(45,54,54),(48,54,57)]
def job(s):
    a,b,c=s; X=((b+c)//2-4+1)//3*3; Y=((a+c)//2-4+1)//3*3
    p=pmf(wh,wv,a,b,c,X,Y); f='sc2/hexw4_%d_%d_%d.log'%s; np.savetxt(f,np.c_[np.arange(243),p]); return f
S=[tuple(m*x for x in s) for s in base for m in (1,2)]
with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,S))
o=subprocess.run(['python3','deconv_new.py','hexw4']+F,capture_output=True,text=True).stdout
R={tuple(map(int,m[:3])):(float(m[4]),float(m[3])) for m in re.findall(r'hexw4_(\d+)_(\d+)_(\d+)\.log roll \d+ fourier res (\S+) e (\S+)',o)}
for s in base:
    t=''
    for m in (1,2):
        q=tuple(m*x for x in s); per=sum((x-54)//3 for x in q); e,r=R[q]; t+="  x%d err %+.1e resid %.0e"%(m,w(e+.38092-per*.5),r)
    print(s,t)
