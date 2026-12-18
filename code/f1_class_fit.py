import numpy as np, glob, itertools
from f1_mean_test import ptilde
ns=sorted(int(f.split('_n')[1][:-4]) for f in glob.glob('f1ad12_n*.npy'))
X=np.array([[np.load(f'f1ad12_n{n}.npy',allow_pickle=True).item()[k][0] for k in ('f1','f2')] for n in ns])
j=(np.array(ns)-96)/12
def lres(Y):
    A=np.c_[j,np.ones_like(j)]; return np.concatenate([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)])
print("n:",ns); print("rms, line only:",np.sqrt((lres(X)**2).mean()).round(4))
for D,lab in ((np.array([0.0463,0.0461]),'theory Delta'),(None,'free Delta')):
    best=(9,)
    grid=np.linspace(0,1,41)
    Ds=[D] if D is not None else [np.array(d) for d in itertools.product(np.linspace(-0.2,0.2,41),repeat=2)]
    for Dd in Ds:
        for e0 in itertools.product(grid,repeat=2):
            P=np.array([ptilde(np.array(e0)+jj*Dd) for jj in j])
            r=np.sqrt((lres(X-P)**2).mean())
            if r<best[0]: best=(r,e0,Dd)
    print(lab,"best rms",round(best[0],4),"e0",np.round(best[1],3),"Delta",np.round(best[2],3))
print("sample-fit e at n=96: [0.904 0.067]")
