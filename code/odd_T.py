"""Odd sizes as the colour-swapped model: train-track orientation reverses, so the Fock translation enters with
the opposite sign (and possibly another base face). Test e(n+6)-e(n) consistency for the three odd residue pairs."""
import numpy as np, sys
sys.argv=['x']
import bn23_fock as F
from odd_shift import Em, v6, wrap
out=[]
for u0 in range(12):
  for v0 in range(12):
    for sg in (1,-1):
      for tsg in (1,-1):
        fk=lambda ex: sg*(F.L@F.path(u0,v0,tsg*ex[0],tsg*ex[1]))
        for vs in (1,-1):
          ea={r:np.array(Em[r])-fk((96+r-1,-1)) for r in (1,3,5,7,9,11)}
          e=np.sqrt(np.mean([wrap(ea[r+6]-ea[r]-vs*v6)**2 for r in (1,3,5)]))
          out.append((e,(u0,v0),sg,tsg,vs))
out.sort(key=lambda t:t[0]); print([("%.4f"%o[0],)+o[1:] for o in out[:5]])
