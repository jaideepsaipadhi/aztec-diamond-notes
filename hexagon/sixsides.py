import numpy as np,sys,json,os,re,subprocess,pickle,shutil
from concurrent.futures import ProcessPoolExecutor
from fastpmf import pmf
from steplaw import labelled
from gnotch import s_gen
from rot import rot,rotT
w=lambda x:(x+.5)%1-.5; C=[(0,15),(0,28),(0,41),(15,0),(28,0),(41,0)]
def T_of(W):
    b,r=W.split('r'); T,_,_=labelled(b)
    for _ in range(int(r)): T=rotT(T)
    return T
def pred(T,t,N,l,r): return w((s_gen(T,t,1-r/N)-T['Y'][0])/2 if r else -(s_gen(T,t,1-l/N)-T['Y'][2])/2)
def job(q):
    W,s,l,r,f=q; wh,wv=np.load(W+'.npy'); a,b,c=s; X=(a//54)*54-3
    p=pmf(wh,wv,a,b,c,X,X+3,starts=[3+i-(1 if i<l else 0) for i in range(a)],ends=[3+c+j+(1 if j>=a-r else 0) for j in range(a)]) if (l or r) else pmf(wh,wv,a,b,c,X,X)
    np.savetxt(f,np.c_[np.arange(243),p])
S=['hexs102r1','hexs102r2','hexw2r1','hexw2r2']
if __name__=='__main__':
    if sys.argv[1]=='pre':
        P={}
        for W in S:
            b,r=W.split('r'); A=np.load(b+'.npy')
            for _ in range(int(r)): A=np.array(rot(*A))
            np.save(W+'.npy',A); shutil.copy(b+'_abs.pkl',W+'_abs.pkl'); T=T_of(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']
            P[W]={"%d_%d"%c:round(pred(T,t,54,*c),6) for c in C}
        json.dump(P,open('prereg_sixsides.json','w'),indent=0); print("ok"); sys.exit()
    P=json.load(open('prereg_sixsides.json'))
    for W in sys.argv[2:]:
        N=int(sys.argv[1]); d='s6/'+W; os.makedirs(d,exist_ok=True); shutil.copy(W+'_abs.pkl',d); Q=[]
        if N==54: Q=[(W,s,0,0,'%s/f_%s_%d_%d_%d.log'%(d,W,*s)) for s in ((54,54,54),(54,54,55),(55,54,54),(54,54,56),(56,54,54))]
        G=[(W,(N,N,N),l*N//54,r*N//54,'%s/n%d_%d_%d.log'%(d,N,l,r)) for l,r in C]
        with ProcessPoolExecutor(2) as ex: list(ex.map(job,Q+G))
        o=subprocess.run(['python3',os.path.abspath('deconv_new.py'),W]+[os.path.abspath(g[4]) for g in G],cwd=d,capture_output=True,text=True).stdout; e0=float(re.search(r'e=(\S+)',o)[1])
        print(W,"N",N," ".join("%s:%+.4f"%(m[0].replace('_','|'),w(float(m[2])-e0-(N-54)/2-P[W][m[0]])) for m in re.findall(r'n\d+_(\d+_\d+)\.log roll \d+ fourier res (\S+) e (\S+)',o)),"maxresid",max(re.findall(r'fourier res (\S+)',o),key=float),flush=True)
