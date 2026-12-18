"""Odd sizes: allow the alignment translation to carry an n-mod-4 dependent correction (α1,β1) for n≡1, (α3,β3) for n≡3."""
import numpy as np, sys, itertools
sys.argv=['x']
import bn23_fock as F
from odd_shift import Em, v6, wrap
fk=lambda ex: -(F.L@F.path(0,6,-ex[0],-ex[1]))
R=range(-4,5); out=[]
for a1,b1,a3,b3 in itertools.product(R,R,R,R):
    sh=lambda n:(a1,b1) if n%4==1 else (a3,b3)
    ea={r:np.array(Em[r])-fk((96+r-1+sh(96+r)[0],-1+sh(96+r)[1])) for r in (1,3,5,7,9,11)}
    e=np.sqrt(np.mean([wrap(ea[r+6]-ea[r]-v6)**2 for r in (1,3,5)]))
    out.append((e,(a1,b1),(a3,b3)))
out.sort(key=lambda t:t[0]); print(out[:6]); print("n hypotheses",len(out))
# distinct relative shifts among best
print(sorted(set((o[2][0]-o[1][0],o[2][1]-o[1][1]) for o in out if o[0]<0.002))[:20])
