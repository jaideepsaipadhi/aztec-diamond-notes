"""Re-test the Fock face discrete-Abel-map prediction (bn23_fock) against the EXACT translation terms."""
import numpy as np, sys
sys.argv=[sys.argv[0]]
import bn23_fock as F
from f1_Tfit import phase
diag2bn={(1,-1):(1,0),(2,-2):(2,0),(1,1):(0,1),(2,0):(1,1),(3,-1):(2,1)}
e00,_=phase('T_0_0.txt')
Tex={bn:((phase(f'T_{ex[0]}_{ex[1]}.txt')[0]-e00)%1) for ex,bn in diag2bn.items()}
bn2diag=lambda a,b:(a+b,b-a)
for perm,lab in (((1,0),'swapped'),((0,1),'window order')):
    rows=[]
    for u0 in range(12):
        for v0 in range(12):
            for sgn in (1,-1):
                for tsg in (1,-1):
                    err=[]
                    for (a,b),T in Tex.items():
                        T=T[list(perm)]; tu,tv=bn2diag(tsg*a,tsg*b)
                        pred=(sgn*(F.L@F.path(u0,v0,tu,tv)))%1
                        err.append(np.abs(((T-pred)+.5)%1-.5))
                    err=np.array(err); rows.append((np.sqrt((err**2).mean()),err.max(),(u0,v0),sgn,tsg))
    rows.sort(key=lambda r:r[0])
    print(lab, "best:",[("rms %.4f max %.4f"%(r[0],r[1]),r[2],r[3],r[4]) for r in rows[:4]])
    vals=sorted(set(round(r[0],4) for r in rows)); print("  distinct rms values (lowest 5):",vals[:5], " #hyp at best:",sum(1 for r in rows if round(r[0],4)==vals[0]),"of",len(rows))
