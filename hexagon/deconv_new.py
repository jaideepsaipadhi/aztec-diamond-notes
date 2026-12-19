import numpy as np,pickle,glob,sys
from scipy.optimize import minimize_scalar
W=sys.argv[1]; new=sys.argv[2:]
q=2/pickle.load(open(W+'_abs.pkl','rb'))['ImB']
runs={tuple(int(x) for x in f[len('f_'+W+'_'):-4].split('_')):np.loadtxt(f)[:,1] for f in sorted(glob.glob('f_%s_5*_*_*.log'%W))}
ks=sorted(runs); P=np.array([runs[k] for k in ks]); K=P.shape[1]
Ph=np.fft.fft(P,axis=1); E3=np.array([np.exp(-2j*np.pi*np.arange(K)*81*j/K) for j in range(3)])
kap=np.fft.fft(P[int(np.argmax([p.max() for p in P]))])
for it in range(200):
    A=(kap[None,:]*E3).T
    M=np.linalg.lstsq(np.r_[A.real,A.imag],np.c_[Ph.real,Ph.imag].T,rcond=None)[0].T
    Mh=M@E3; kap=np.sum(np.conj(Mh)*Ph,0)/np.sum(abs(Mh)**2,0); s=np.real(np.fft.ifft(kap)).sum(); kap/=s; M*=s
def Mth(e):
    m=np.arange(-30,31); p=np.exp(-np.pi*q*(m-e)**2); return np.array([p[(m%3)==j].sum() for j in range(3)])/p.sum()
def conv3(a,b): return np.array([sum(a[i]*b[(j-i)%3] for i in range(3)) for j in range(3)])
def efrom(Mr,D):
    Mt=conv3(Mr/Mr.sum(),D); g=np.linspace(-1.5,1.5,601); e0=g[np.argmin([np.sum((Mth(x)-Mt)**2) for x in g])]
    r=minimize_scalar(lambda e: np.sum((Mth(e)-Mt)**2),bounds=(e0-.01,e0+.01),method='bounded'); return r.x,np.sqrt(r.fun)
tot=lambda er: sum(efrom(Mr,Mth(er))[1]**2 for Mr in M)
g=np.linspace(-.5,.5,201); er=g[np.argmin([tot(x) for x in g])]; er=minimize_scalar(tot,bounds=(er-.01,er+.01),method='bounded').x
D=Mth(er); print("base (54,54,54) e=%.5f"%efrom(M[ks.index((54,54,54))],D)[0])
A=(kap[None,:]*E3).T
for f in new:
    p=np.loadtxt(f)[:,1]; best=None
    for sft in range(K):
        ph=np.fft.fft(np.roll(p,-sft)); Mr=np.linalg.lstsq(np.r_[A.real,A.imag],np.r_[ph.real,ph.imag],rcond=None)[0]
        res=np.abs(ph-A@Mr).max()
        if best is None or res<best[0]: best=(res,sft,Mr)
    e,fr=efrom(best[2],D); print(f,"roll",best[1],"fourier res %.1e"%best[0],"e %.5f (fit %.1e)"%(e,fr))
