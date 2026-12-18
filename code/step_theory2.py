"""Direct test of the one-step rule on corner-fixed (BN-aligned) diamonds of every size n = 96..107:
e(n+1) - e(n) = ± [u(q0,i(n)) - u(p0,j(n))]  (BdT Thm 16: d -> d + beta_1 - delta_1 per size)."""
import numpy as np, pickle, sys, itertools
sys.argv=['x']
from f1_Tfit import phase
from odd_shift import wrap
d=pickle.load(open('abs_curve.pkl','rb')); L=d['L']; myu=lambda e:(-L@e); E=lambda *k: sum(np.eye(10)[i] for i in k)
ea={r:phase(f'al_{r}.txt')[0] for r in range(12)}
for r in range(12): print(r, ea[r].round(4))
q0=[0,1,9]; p0=[2,3]
best=[]
for oi,oj,si,sj,sg in itertools.product(range(3),range(2),(1,-1),(1,-1),(1,-1)):
    st=lambda m: sg*myu(E(q0[(si*m+oi)%3])-E(p0[(sj*m+oj)%2]))
    res=np.array([wrap(ea[r+1]-ea[r]-st(96+r)) for r in range(11)])
    best.append((np.sqrt((res**2).mean()),oi,oj,si,sj,sg,res))
best.sort(key=lambda t:t[0])
for b in best[:4]: print("rms %.4f offsets %d %d dirs %d %d sign %d"%b[:6])
print("per-step residuals of best:",b and best[0][6].round(4).tolist())
print("\n--- free cyclic orders on the q0 and p0 tentacles, both signs, also q∞/p∞ sides ---")
sides={'q0':[9,0,1],'qi':[4,5,6],'p0':[2,3],'pi':[7,8]}
best=[]
for qs in ('q0','qi'):
  for ps in ('p0','pi'):
    for qperm in itertools.permutations(sides[qs]):
      for pperm in itertools.permutations(sides[ps]):
        for oj in range(2):
          for sg in (1,-1):
            st=lambda m: sg*myu(E(qperm[m%3])-E(pperm[(m+oj)%2]))
            res=np.array([wrap(ea[r+1]-ea[r]-st(96+r)) for r in range(11)])
            best.append((np.sqrt((res**2).mean()),qs,ps,qperm,pperm,oj,sg,res))
best.sort(key=lambda t:t[0])
for b in best[:5]: print("rms %.5f %s %s q-order %s p-order %s offset %d sign %d"%b[:7])
print("residuals:",best[0][7].round(4).tolist())
