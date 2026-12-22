import numpy as np,sys,subprocess,re,os,shutil,json
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
w=lambda x:(x+.5)%1-.5; P=json.load(open('prereg_steps.json'))['pred']; N=int(sys.argv[1])
S=[(0,0,0),(1,0,0),(2,0,0),(0,2,0),(0,0,1),(0,0,2),(2,0,2),(1,2,2)]
def job(q):
    W,s=q; wh,wv=np.load(W+'.npy'); p=pmf(wh,wv,*[N+x for x in s],N-3,N-3); np.savetxt('s27t/%s_%d/f_%s_%d_%d_%d.log'%(W,N,W,*[N+x for x in s]),np.c_[np.arange(243),p]); return p.min()
for W in sys.argv[2:]:
    D='s27t/%s_%d'%(W,N); os.makedirs(D,exist_ok=True); shutil.copy(W+'_abs.pkl',D)
    with ProcessPoolExecutor(2) as ex: mn=min(ex.map(job,[(W,s) for s in S]))
    o=subprocess.run(['python3','../../deconv.py',W],cwd=D,capture_output=True,text=True).stdout.split('e_ref')[-1]
    R={tuple(int(x)-N for x in m[:3]):(float(m[3]),float(m[4])) for m in re.findall(r'\((\d+), (\d+), (\d+)\) e (\S+) res (\S+)',o)}
    e0=R[(0,0,0)][0]; print(W,"N",N,"min prob %.0e fit-res max %.0e"%(mn,max(r[1] for r in R.values()))," ".join("%d%d%d:%+.1e"%(*s,w(R[s][0]-e0-P[W]["%d_%d_%d"%s])) for s in S[1:]),flush=True)
