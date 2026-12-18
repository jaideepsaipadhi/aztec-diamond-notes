import numpy as np, itertools, pickle
d=pickle.load(open('abs_curve.pkl','rb')); L=d['L']
myu=lambda eps: (-L@eps)
E=lambda *ks: sum(np.eye(10)[k] for k in ks)
V=myu(2*E(9,0,1)-3*E(2,3)); print("V_th per N:",(V%1).round(5),"  measured per N: ±(0.02313,0.02307)")
u8D=np.array([0.01133+0.96061,0.32755+0.9089])%1; d78=np.array([0.1073,0.3002])
import sys
if 'T' in sys.argv: u8D=np.array([0.3665,0.9598])
uD={8:u8D,7:(u8D+2*d78)%1}
emeas=np.array([0.3945,0.7796]); N=16
rows=[]
for p in (7,8):
  for q in (9,0,1):
    for pk in (2,3):
      for Dl in itertools.product((0,.5),repeat=2):
        t=(np.array(Dl)-uD[p]+myu(E(q)-E(pk)))%1
        for vs in (1,-1):
          ep=(N*vs*V+t)%1
          for s in (1,-1):
            for perm in ((0,1),(1,0)):
              m=(s*emeas[list(perm)])%1
              err=np.abs(((ep-m)+.5)%1-.5)
              rows.append((err.max(),p,q,pk,Dl,vs,s,perm,ep.round(4),m.round(4)))
rows.sort(key=lambda r:r[0])
for r in rows[:8]: print("maxerr %.4f p∞1=%d q01=%d p0k=%d Δ=%s Vsign=%d s=%d perm=%s pred=%s meas=%s"%r)
print("hypotheses",len(rows))
print("\nconsistent with measured velocity (perm id, s=+1, Vsign=+1):")
for r in [r for r in rows if r[5]==1 and r[6]==1 and r[7]==(0,1)][:6]: print("maxerr %.4f p∞1=%d q01=%d p0k=%d Δ=%s Vsign=%d s=%d perm=%s pred=%s meas=%s"%r)
print("\n+ alignment translation by a measured BN step T(a,b):")
T={(0,0):np.zeros(2),(1,0):np.array([0.2913,0.6292]),(2,0):np.array([0.6300,0.2909]),(0,1):np.array([0.5589,0.3879]),(1,1):np.array([0.8489,0.0161]),(2,1):np.array([0.1895,0.6793])}
rows2=[]
for r in rows:
    _,p,q,pk,Dl,vs,s,perm,ep,m=r
    if not ((vs==s)): continue
    for ab,Tv in T.items():
        for st in (1,-1):
            m2=(s*((emeas-st*Tv)%1)[list(perm)])%1
            err=np.abs(((ep-m2)+.5)%1-.5); rows2.append((err.max(),p,q,pk,Dl,s,perm,ab,st))
rows2.sort(key=lambda r:r[0]); print("hypotheses",len(rows2))
for r in rows2[:6]: print("maxerr %.4f p∞1=%d q01=%d p0k=%d Δ=%s s=%d perm=%s T%s sign %d"%r)
