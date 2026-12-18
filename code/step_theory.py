"""Theory: Boutillier-de Tiliere Thm 16 removes one train-track pair per size step, d -> d + beta_1 - delta_1.
So at fixed corner the shift moves by one 'angle step' per size:  e_a(n+1) - e_a(n) = u(q0,i(n)) - u(p0,j(n)),
i(n) cycling mod l=3, j(n) cycling mod k=2. Over 6 steps this sums to the BN velocity 2Σq0 - 3Σp0.
Test against the aligned phases inferred for all 12 residues (centred phase minus the Fock alignment term)."""
import numpy as np, pickle, sys, itertools
sys.argv=['x']
import bn23_fock as F
from odd_shift import Em, wrap
d=pickle.load(open('abs_curve.pkl','rb')); L=d['L']; myu=lambda e:(-L@e); E=lambda *k: sum(np.eye(10)[i] for i in k)
q0=[0,1,9]; p0=[2,3]                      # BN labels i=0,1,2 and j=0,1 (block-structure rule)
fock=lambda ex: -(F.L@F.path(0,6,-ex[0],-ex[1]))
ea={r:np.array(Em[r])-fock((96+r-1,-1)) for r in range(12)}
best=[]
for oi,oj,si,sj,sg in itertools.product(range(3),range(2),(1,-1),(1,-1),(1,-1)):
    step=lambda m: sg*myu(E(q0[(si*m+oi)%3])-E(p0[(sj*m+oj)%2]))
    pred={0:np.zeros(2)}
    for r in range(1,12): pred[r]=pred[r-1]+step(96+r-1)
    for par,rs in (('even',[0,2,4,6,8,10]),('all',range(12))):
        res=np.array([wrap(ea[r]-ea[0]-pred[r]) for r in rs]); 
        best.append((np.sqrt((res**2).mean()),par,oi,oj,si,sj,sg,res.round(3)))
for par in ('even','all'):
    b=sorted([x for x in best if x[1]==par],key=lambda t:t[0])[:3]
    for x in b: print(par,"rms %.4f"%x[0],"offsets",x[2:4],"dirs",x[4:6],"sign",x[6])
    print("  residuals of best:",b[0][7].tolist())
