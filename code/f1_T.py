"""Exact-mean phase for BN translations (class 0, BN-aligned weights), windows ±(n/4,n/4)."""
import numpy as np, subprocess, sys
sys.argv=[sys.argv[0]]
import bn23_aligned as AL
exs=[(0,0),(1,-1),(2,-2),(1,1),(2,0),(3,-1)]
for ex in exs:
    WU,WV=AL.shifted(96,ex)
    fn=f'w_T_{ex[0]}_{ex[1]}.txt'
    open(fn,'w').write(' '.join(map(str,np.ravel(WU)))+'\n'+' '.join(map(str,np.ravel(WV))))
    rows=[]
    for n in range(96,697,12):
        q=n//4; o=subprocess.run(f'./f1big {n} 24 {q} {q} {-q} {-q} < {fn}',shell=True,capture_output=True,text=True).stdout.split()
        rows.append(list(map(float,o)))
    np.savetxt(f'T_{ex[0]}_{ex[1]}.txt',rows); print(ex,'done',flush=True)
