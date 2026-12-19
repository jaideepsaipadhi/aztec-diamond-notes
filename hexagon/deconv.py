import numpy as np,pickle,glob,sys
from scipy.optimize import minimize_scalar
W=sys.argv[1]; q=2/pickle.load(open(W+'_abs.pkl','rb'))['ImB']
runs={tuple(int(x) for x in f[len('f_'+W+'_'):-4].split('_')):np.loadtxt(f)[:,1] for f in sorted(glob.glob('f_%s_*.log'%W)) if np.loadtxt(f).ndim==2}
ks=sorted(runs); P=np.array([runs[k] for k in ks]); K=P.shape[1]
Ph=np.fft.fft(P,axis=1); sh=np.exp(-2j*np.pi*np.arange(K)*81/K)  # shift by 81
E3=np.array([sh**j for j in range(3)])  # 3 x K
i0=int(np.argmax([np.max(p) for p in P])); kap=np.fft.fft(P[i0])
for it in range(200):
    # M per run: P_hat = kap * sum_j M_j E3_j
    A=(kap[None,:]*E3).T  # K x 3
    M=np.linalg.lstsq(np.r_[A.real,A.imag],np.c_[Ph.real,Ph.imag].T,rcond=None)[0].T
    Mh=M@E3
    kap=np.sum(np.conj(Mh)*Ph,0)/np.sum(abs(Mh)**2,0)
    s=np.real(np.fft.ifft(kap)).sum(); kap/=s; M*=s
res=np.abs(Ph-kap[None,:]*(M@E3)).max(); print("max residual in Fourier",res)
def Mth(e):
    m=np.arange(-30,31); p=np.exp(-np.pi*q*(m-e)**2); return np.array([p[(m%3)==j].sum() for j in range(3)])/p.sum()
out={}
for k,Mr in zip(ks,M):
    Mr=Mr/Mr.sum()
    r=minimize_scalar(lambda e: np.sum((Mth(e)-Mr)**2),bounds=(-1.5,1.5),method='bounded')
    # scan to avoid local minima
    grid=np.linspace(-1.5,1.5,601); e0=grid[np.argmin([np.sum((Mth(g)-Mr)**2) for g in grid])]
    r=minimize_scalar(lambda e: np.sum((Mth(e)-Mr)**2),bounds=(e0-.01,e0+.01),method='bounded')
    out[k]=(r.x,np.sqrt(r.fun)); print(k,"M",np.round(Mr,6),"e %.5f fit-res %.1e"%(r.x,np.sqrt(r.fun)))
pickle.dump(out,open('deconv_%s.pkl'%W,'wb'))
# gauge fix: true M_r = M_r (*) D(e_ref) on Z3
def conv3(a,b): return np.array([sum(a[i]*b[(j-i)%3] for i in range(3)) for j in range(3)])
def fitall(eref):
    D=Mth(eref); tot=0; es={}
    for k,Mr in zip(ks,M):
        Mt=conv3(Mr/Mr.sum(),D)
        grid=np.linspace(-1.5,1.5,301); e0=grid[np.argmin([np.sum((Mth(g)-Mt)**2) for g in grid])]
        r=minimize_scalar(lambda e: np.sum((Mth(e)-Mt)**2),bounds=(e0-.02,e0+.02),method='bounded')
        tot+=r.fun; es[k]=(r.x,np.sqrt(r.fun))
    return tot,es
g=np.linspace(-0.5,0.5,201); vals=[fitall(x)[0] for x in g]; x0=g[int(np.argmin(vals))]
r=minimize_scalar(lambda x: fitall(x)[0],bounds=(x0-.01,x0+.01),method='bounded'); tot,es=fitall(r.x)
print("e_ref",r.x,"total res",np.sqrt(tot))
for k in ks: print(k,"e %.5f res %.1e"%es[k])
pickle.dump(es,open('deconv_%s.pkl'%W,'wb'))
