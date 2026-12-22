import numpy as np,sys,subprocess,re,itertools,os,shutil
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
from steplaw import labelled,e_rel
w=lambda x:(x+.5)%1-.5
def job(q):
    W,s=q; wh,wv=np.load(W+'.npy'); p=pmf(wh,wv,*s,51,51); np.savetxt('s27t/%s/f_%s_%d_%d_%d.log'%(W,W,*s),np.c_[np.arange(243),p]); return p.min()
for W in sys.argv[1:]:
    os.makedirs('s27t/'+W,exist_ok=True); shutil.copy(W+'_abs.pkl','s27t/'+W)
    S=[(54+i,54+j,54+k) for i,j,k in itertools.product(range(3),repeat=3)]
    with ProcessPoolExecutor(2) as ex: mn=min(ex.map(job,[(W,s) for s in S]))
    o=subprocess.run(['python3','../../deconv.py',W],cwd='s27t/'+W,capture_output=True,text=True).stdout.split('e_ref')[-1]
    R={tuple(map(int,m[:3])):(float(m[3]),float(m[4])) for m in re.findall(r'\((\d+), (\d+), (\d+)\) e (\S+) res (\S+)',o)}
    T,cyc,err=labelled(W); D={s:w(R[s][0]-e_rel(T,*[x-54 for x in s])) for s in S}; e0=D[(54,54,54)]
    dv=np.array([w(D[s]-e0) for s in S]); i=int(np.argmax(abs(dv)))
    print(W,"min prob %.0e fit-res max %.0e cycle-1 %.0e label err %.0e | 26 steps from e(54^3): max err %.1e at %s rms %.1e"%(mn,max(r[1] for r in R.values()),cyc-1,err,abs(dv).max(),S[i],np.sqrt((dv**2).mean())),flush=True)
