"""Fixed-depth notch on generic weights: de = d/2 [A(s(eta)) - A(Y_{a+c})]; s = zero of the boundary action differential in (max K, min Y)."""
import numpy as np,sys,subprocess,re,json,os,pickle
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import brentq
from fastpmf import pmf
from steplaw import labelled
w=lambda x:(x+.5)%1-.5
def s_gen(T,t,eta):
    P=np.pi; M=1j*t*np.arange(-12,13)
    g=lambda u: (P/np.sin(P*(u+M))).sum().real
    h=lambda u: (P/np.tan(P*(u+M))).sum().real
    X,Y,K=(np.array(list(T[F].values())) for F in 'XYK')
    f=lambda u: sum(-g(u-p)-g(u-q)+g(u-r)-(h(u-r)-h(u-p))+eta*(h(u-q)-h(u-p)) for p,q,r in zip(K,Y,X))
    lo,hi=K.max()+1e-9,Y.min()-1e-9; xs=np.linspace(lo,hi,1501); v=np.array([f(x) for x in xs]); z=np.where(np.sign(v[:-1])!=np.sign(v[1:]))[0]
    z=[i for i in z if abs(v[i])+abs(v[i+1])<1e4]; r=[brentq(f,xs[i],xs[i+1]) for i in z]; assert len(r)==1,r; return r[0]
def predict(W,N,k,d=1):
    T,_,_=labelled(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']; return w(d/2*(s_gen(T,t,1-k/N)-T['Y'][(2*N)%3]))
def job(q):
    W,N,k,d=q; wh,wv=np.load(W+'.npy'); p=pmf(wh,wv,N,N,N,N-3,N-3,ends=[N+j+(d if j>=N-k else 0) for j in range(N)])
    f=os.path.abspath('sc2/g_%s_N%d_k%03d_d%d.log'%(W,N,k,d)); np.savetxt(f,np.c_[np.arange(243),p]); return f
def measure(W,N,ks,ddir,d=1):
    with ProcessPoolExecutor(2) as ex: F=list(ex.map(job,[(W,N,k,d) for k in ks]))
    o=subprocess.run(['python3',os.path.abspath('deconv_new.py'),W]+F,cwd=ddir,capture_output=True,text=True).stdout
    e0=float(re.search(r'e=(\S+)',o)[1]); return {int(m[0]):(w(float(m[2])-e0-(N-54)/2),m[1]) for m in re.findall(r'k(\d+)_d\d\.log roll \d+ fourier res (\S+) e (\S+)',o)}
if __name__=='__main__':
    W,N,dd=sys.argv[1],int(sys.argv[2]),sys.argv[3]; ks=list(map(int,sys.argv[4].split(',')))
    T,_,_=labelled(W); t=pickle.load(open(W+'_abs.pkl','rb'))['ImB']; R=measure(W,N,ks,dd)
    for k in ks:
        p=w((s_gen(T,t,1-k/N)-T['Y'][(2*N)%3])/2); print(W,"N",N,"k",k,"mod",k%3,"pred %+.5f meas %+.5f diff %+.5f resid %s"%(p,R[k][0],w(R[k][0]-p),R[k][1]),flush=True)
