import numpy as np
from scipy.optimize import least_squares
K=54
runs=[((48,48,48),'d54_48.log',9*48//2-9),((51,51,51),'d54_51.log',9*51//2-9),((54,54,54),'d54_54.log',9*54//2-9),((57,57,57),'d54_57.log',9*57//2-9)]
for abc in [(51,48,48),(54,48,48),(48,51,48),(48,48,51)]:
    a,b,c=abc; X0=(b+c)//2; Y0=(a+c)//2; runs.append((abc,f'dd_{a}_{b}_{c}.log',3*(2*Y0-X0)-9))
data=[]
for abc,fn,cen in runs:
    a,b,c=abc; X0=(b+c)//2; Y0=(a+c)//2
    data.append((abc,np.loadtxt(fn)[:,1],3*(2*Y0-X0)-cen))
nL=16; ms=np.arange(-4,5); R=len(data)
def model(par):
    q=par[0]; es=par[1:1+R]; L=np.abs(par[1+R:]); L/=L.sum(); out=[]
    for k,(abc,p,o) in enumerate(data):
        D=np.exp(-np.pi*q*(ms-np.clip(es[k],-3,3))**2); D/=D.sum(); pr=np.zeros(K)
        for m,dm in zip(ms,D):
            for j,lo in enumerate(L): pr[(9*m+j-8+o)%K]+=dm*lo
        out.append(pr)
    return out
def res(par): return np.concatenate([np.sqrt(np.maximum(p,1e-14))-np.sqrt(m) for (_,p,_),m in zip(data,model(par))])
rng=np.random.default_rng(1); best=None
for t in range(20):
    r=least_squares(res,np.r_[rng.uniform(1.5,3),rng.uniform(-.5,.5,R),np.ones(nL)/nL],bounds=([0.3]+[-3]*R+[0]*nL,[8]+[3]*R+[1]*nL))
    if best is None or r.cost<best.cost: best=r
print("q=%.4f cost %.2e"%(best.x[0],best.cost))
for (abc,_,_),e in zip(data,best.x[1:1+R]): print(abc,"e = %.4f"%(e%1))
