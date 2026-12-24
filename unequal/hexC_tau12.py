# REGISTERED 23:23: tau = 1.2, real twist only, m = 3, l = .3 (inside lam_r N for N >= 16). Prediction: the local term decays between N and 3N/2 (tau <= 1 technical); if flat, evidence that tau <= 1 matters.
"""(Fix after first run: heights measured from N/2, so subtract z*N/2, as hexA does for the cut.) Prediction registered 23:06 (RATIO.md): at complex twist z = l + 2 pi i m the local term c_N(z) = G_N(z) - LG(N,z) agrees between hexagon sizes N and 3N/2 (same window, same field), up to exponentially small error. Measured: |exp(c_N - c_{3N/2}) - 1|."""
import sys
sys.argv_extra=sys.argv[1:]
import subprocess,math,cmath,numpy as np
sys.argv=['x','1.2','0.1','0.1']
import macro2 as M2; from macro2 import *
def LGc(N,z,tt):
    d=np.arange(-3*N,3*N+1)-N/2; e=z*d-2*math.pi/tau*(d+tt)**2; e0=-2*math.pi/tau*(d+tt)**2
    mx=e.real.max(); m0=e0.max(); return (mx+np.log(np.exp(e-mx).sum()))-(m0+math.log(np.exp(e0-m0).sum()))
def G(Nhex,m,zs):
    X=Hex(Hx(tau,t),(Nhex,)*3); co={}; fc=[(a,b,-a-b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]; cl=[(f[1]+2*f[2])%3 for f in fc]; nc=[cl.count(k) for k in range(3)]
    for f,k in zip(fc,cl):
        wt=1/(3*nc[k])
        for j in range(3*Nhex):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: q=(X.iw[w],X.ib[b]); co[q]=co.get(q,0)+wt
    Cw=np.array([co.get((a,b),0) for a,b in zip(X.r.tolist(),X.c.tolist())])
    L=[0.,0.]+[x for zz in zs for x in (zz.real,zz.imag)]
    buf=np.array([len(X.W),len(X.r),len(L)//2],np.int32).tobytes()+X.r.astype(np.int32).tobytes()+X.c.astype(np.int32).tobytes()+X.v.astype(float).tobytes()+Cw.tobytes()+np.array(L).tobytes()
    o=np.frombuffer(subprocess.run(['/tmp/cdet'],input=buf,capture_output=True).stdout).reshape(-1,2)
    return [complex(a-o[0,0],b-o[0,1]) for a,b in o[1:]]
for N in (int(a) for a in sys.argv_extra):
    m=3; l=0.3; zs=[l+0j]
    c={Nh:np.array([g-z*Nh/2-LGc(Nh,z,t) for g,z in zip(G(Nh,m,zs),zs)]) for Nh in (N,3*N//2)}
    print("N",N," ".join("%.2e"%abs(cmath.exp(a-b)-1) for a,b in zip(c[N],c[3*N//2])),flush=True)
