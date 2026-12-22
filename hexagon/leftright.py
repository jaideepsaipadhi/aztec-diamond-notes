"""Notches on both vertical sides: right (top kR ends raised 1): +1/2[A(s)-A(Y_{a+c})]; left (bottom kL starts lowered 1): -1/2[A(s)-A(Y_{-1})]."""
import numpy as np,sys,json,os,re,subprocess,pickle
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
from steplaw import labelled
from gnotch import s_gen
w=lambda x:(x+.5)%1-.5
C54=[(15,0),(28,0),(41,0),(15,40),(28,28),(41,20),(47,47)]
cases=lambda N:[(l*N//54,r*N//54) for l,r in C54]
def preds(W,N):
    T,_,_=labelled(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']; Y=T['Y']; o={}
    for l,r in cases(N): o["%d_%d"%(l,r)]=round(w(-(s_gen(T,t,1-l/N)-Y[2])/2+((s_gen(T,t,1-r/N)-Y[(2*N)%3])/2 if r else 0)),6)
    return o
def job(q):
    W,N,l,r=q; wh,wv=np.load(W+'.npy')   # whole picture shifted up by one weight period (3) so that y>=0
    p=pmf(wh,wv,N,N,N,N-3,N,starts=[3+i-(1 if i<l else 0) for i in range(N)],ends=[3+N+j+(1 if j>=N-r else 0) for j in range(N)])
    f=os.path.abspath('sc2/lr_%s_N%d_%d_%d.log'%(W,N,l,r)); np.savetxt(f,np.c_[np.arange(243),p]); return f
if __name__=='__main__':
    if sys.argv[1]=='pre': json.dump({W+' N%d'%N:preds(W,N) for W in ('hexw2','hexs102') for N in (54,108)},open('prereg_lr.json','w'),indent=0); sys.exit()
    W,N,dd=sys.argv[1],int(sys.argv[2]),sys.argv[3]; P=json.load(open('prereg_lr.json'))[W+' N%d'%N]
    with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,[(W,N,0,0)]+[(W,N,*c) for c in cases(N)]))
    o=subprocess.run(['python3',os.path.abspath('deconv_new.py'),W]+F,cwd=dd,capture_output=True,text=True).stdout; e0=float(re.search(r'e=(\S+)',o)[1])
    for m in re.findall(r'N\d+_(\d+_\d+)\.log roll \d+ fourier res (\S+) e (\S+)',o):
        de=w(float(m[2])-e0-(N-54)/2); print(W,"N",N,"L_R",m[0],"meas %+.5f err %+.5f resid %s"%(de,w(de-P.get(m[0],0)),m[1]),flush=True)
