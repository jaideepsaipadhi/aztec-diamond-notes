"""Several fixed-depth notches (list of k, one unit each): de = 1/2 sum_j [A(s(1-k_j/N)) - A(Y_{a+c+j})]  (additive)."""
import numpy as np,sys,json,os,re,subprocess,pickle
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
from steplaw import labelled
from gnotch import s_gen
w=lambda x:(x+.5)%1-.5
C54=[(40,15),(30,20),(29,27),(47,8),(28,28),(16,16,16),(41,26,9)]
def cases(N): return [tuple(k*N//54+(1 if N>54 and i==0 else 0) for i,k in enumerate(c)) if len(set(c))==len(c) else tuple(k*N//54 for k in c) for c in C54]
def preds(W,N):
    T,_,_=labelled(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']; Y=T['Y']; o={}
    for c in cases(N):
        S=sum(s_gen(T,t,1-k/N) for k in c)/2; o[str(c)]=(round(w(S-sum(Y[(2*N+j)%3] for j in range(len(c)))/2),6),round(w(S-len(c)*Y[(2*N)%3]/2),6))
    return o
def job(q):
    W,N,c=q; wh,wv=np.load(W+'.npy'); p=pmf(wh,wv,N,N,N,N-3,N-3,ends=[N+j+sum(j>=N-k for k in c) for j in range(N)])
    f=os.path.abspath('sc2/tn_%s_N%d_%s.log'%(W,N,'-'.join(map(str,c)))); np.savetxt(f,np.c_[np.arange(243),p]); return f
if __name__=='__main__':
    if sys.argv[1]=='pre':
        json.dump({W+' N%d'%N:preds(W,N) for W in ('hexw2','hexs102') for N in (54,108)},open('prereg_twonotch.json','w'),indent=0); sys.exit()
    W,N,dd=sys.argv[1],int(sys.argv[2]),sys.argv[3]; P=json.load(open('prereg_twonotch.json'))[W+' N%d'%N]
    with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,[(W,N,c) for c in cases(N)]))
    o=subprocess.run(['python3',os.path.abspath('deconv_new.py'),W]+F,cwd=dd,capture_output=True,text=True).stdout; e0=float(re.search(r'e=(\S+)',o)[1])
    for m in re.findall(r'N\d+_([\d-]+)\.log roll \d+ fourier res (\S+) e (\S+)',o):
        c=tuple(map(int,m[0].split('-'))); de=w(float(m[2])-e0-(N-54)/2); a,b=P[str(c)]
        print(W,"N",N,c,"meas %+.5f  err(Y shifts) %+.5f  err(old form) %+.5f resid %s"%(de,w(de-a),w(de-b),m[1]),flush=True)
