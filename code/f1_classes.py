"""All 12 size classes (exact means, centred weights). Test: e_centred(n) = e_aligned(n) + Fock(ex=(n-1,-1)),
with e_aligned(n) linear in n (BN's shift formula extended to every size)."""
import numpy as np, itertools, sys
sys.argv=[sys.argv[0]]
from f1_Tfit import phase
import bn23_fock as F
E=np.array([phase(f'cls_{r}.txt')[0] for r in range(12)])
for r in range(12): print(r, E[r].round(4))
u0,v0,sg,tsg=0,6,-1,-1
fock=lambda ex: (sg*(F.L@F.path(u0,v0,tsg*ex[0],tsg*ex[1])))
Ea=np.array([(E[r]-fock((96+r-1,-1)))%1 for r in range(12)])
print("inferred aligned phases e_a(96+r):"); print(Ea.round(4))
best=[]
for m in itertools.product(range(12),repeat=2):
    c=np.array(m)/12.0     # per-size increment candidates (mod 1), consistent with 12c = Δ12 only loosely; test all
    res=((Ea-Ea[0]-np.outer(np.arange(12),c))+.5)%1-.5
    res-= np.angle(np.exp(2j*np.pi*res).mean(0))/(2*np.pi)
    best.append((np.sqrt((res**2).mean()),m,res))
best.sort(key=lambda t:t[0])
for b in best[:3]: print("lift",b[1],"rms %.4f"%b[0])
# finer: free per-size slope
from scipy.optimize import minimize
def f(c):
    res=((Ea-Ea[0]-np.outer(np.arange(12),c))+.5)%1-.5; res-=res.mean(0); return np.sqrt((res**2).mean())
r=min((minimize(f,np.array(b[1])/12,method='Nelder-Mead') for b in best[:5]),key=lambda r:r.fun)
print("free per-size slope",r.x.round(5),"rms %.4f"%r.fun,"; 12*slope mod 1 =",(12*r.x%1).round(4),"vs Δ12 (0.0463,0.0461)")
print("raw centred phases linear? (no Fock):",round(min(f(np.array(b[1])/12) for b in best),4))
print("\n e_a(96+r+6) - e_a(96+r)  vs  -v6 = (0.02313, 0.02307):")
for r in range(6):
    d=((Ea[r+6]-Ea[r])+.5)%1-.5; print(" r=%d %s  %s"%(r,d.round(4),"even" if r%2==0 else "odd"))
print("\n odd sizes: search base face (and sign conventions) so that e_a(n+6)-e_a(n) = -v6")
v6=np.array([0.02313,0.02307]); out=[]
for a in range(12):
  for b in range(12):
    for s2 in (1,-1):
      for t2 in (1,-1):
        fk=lambda ex:(s2*(F.L@F.path(a,b,t2*ex[0],t2*ex[1])))
        Eo={r:(E[r]-fk((96+r-1,-1)))%1 for r in (1,3,5,7,9,11)}
        err=[((Eo[r+6]-Eo[r]-v6)+.5)%1-.5 for r in (1,3,5)]
        out.append((np.sqrt((np.array(err)**2).mean()),(a,b),s2,t2))
out.sort(key=lambda t:t[0]); print([("%.4f"%o[0],o[1],o[2],o[3]) for o in out[:6]])
