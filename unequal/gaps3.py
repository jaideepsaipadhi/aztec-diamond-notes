import sys,re; sys.argv=['x']
import numpy as np
from g2pred import full; import pinch3 as P3; from pinch import crit
sh=lambda s:((s[1]+s[2])/2,(s[0]+s[2])/2,(s[0]+s[1])/2)
print("old cases: error, gap, error*e^gap")
for L in open('p1.txt').readlines()+open('p2.txt').readlines():
    m=re.search(r'tau (\S+) sides \((.*?)\)',L)
    if not m: continue
    tau=float(m[1]); s=tuple(int(v) for v in m[2].split(',')); e=max(float(v) for v in L.split('unexpanded:')[1].split('|')[0].split()); g=full(tau,sh(s))['gap']; print("RES",tau,s,"%.1e %.2f %.3f"%(e,g,e*np.exp(g)))
print("candidates")
for tau in (.3,.35,.4):
    for s in ((13,19,27),(15,17,27),(15,19,31),(15,21,33),(17,21,35),(17,19,33),(16,20,34),(19,23,39),(19,25,37),(20,24,38),(21,29,41),(20,26,40),(14,18,28),(14,18,30)):
        try: r=full(tau,sh(s)); w=P3.W(sh(s),tau).real; w=w/w.sum()
        except Exception as ex: continue
        if r['gap']>6 and w[0]<.98: print("RES",tau,s,"gap %.2f F %.2f"%(r['gap'],crit(sh(s),tau)[1]),np.round(w[:4],3),flush=True)
