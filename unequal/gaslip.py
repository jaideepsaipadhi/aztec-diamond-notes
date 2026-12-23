"""Gas points x,x' of the same region: is c-(x)-c+(x') <= d(x,x') = max over the inner oval of (F_x-F_x')?  c- = higher minimum, c+ = lower maximum of F on O_j. (Needed for: a weight between c- and c+ that is Lipschitz for d.)
Also with lam(x') in place of c+(x') on interface points (lam>c+)."""
import numpy as np
from levels2 import Lev
for tau,a in [(.3,(1.5,1.5,1.)),(.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.4,(2.5,2.,1.5)),(.65,(1.5,1.5,1.)),(.5,(1.375,1.375,1.)),(.8,(2.,2.,1.)),(.65,(3.,2.5,1.))]:
    S=Lev(tau,a); L=S.l[:,-1,:]; G=S.G[-1]; l0=S.l[:,S.jc,0]
    for j,sg in ((0,1),(1,-1)):
        X=[];cm=[];cp=[]
        for p in np.linspace(-1,1,161):
            q=np.linspace(-1,1,161); Y=np.stack([p*a[0]+0*q,q*a[1],-p*a[0]-q*a[1]],1); f=sg*G+Y@L; mx=(f>np.roll(f,1,1))&(f>=np.roll(f,-1,1)); mn=(f<np.roll(f,1,1))&(f<=np.roll(f,-1,1)); ok=(mx.sum(1)==2)&(abs(Y[:,2])<a[2])
            for t in np.where(ok)[0]: X.append(Y[t]); cp.append(f[t][mx[t]].min()); cm.append(f[t][mn[t]].max())
        X=np.array(X);cm=np.array(cm);cp=np.array(cp); n=len(X)
        if n>1500: I=np.random.default_rng(1).choice(n,1500,False); X,cm,cp=X[I],cm[I],cp[I]
        XL=X@L; w=1e9; arg=None; lam=X@l0; w2=1e9
        for i in range(len(X)):
            d=(XL[i]-XL).max(1); v=cp+d-cm[i]; k=v.argmin()
            if v[k]<w: w=v[k];arg=(X[i],X[k])
            m=lam>cp
            if m.any(): w2=min(w2,(lam[m]+d[m]-cm[i]).min())
        print("RES tau",tau,"a",a,"oval",j+1,"gas points",n,"min over pairs of c+(x')+d-c-(x): %.4f"%w,"at",np.round(arg[0],2),np.round(arg[1],2),"| interface x': %.4f"%w2,"| min gap c+-c- %.4f"%(cp-cm).min(),flush=True)
