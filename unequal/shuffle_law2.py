import sys; sys.argv=['x']
from aztec_macro import *
for b in (.3,.4):
    for t in (.1,.3):
        for n in (20,28,36,44,52):
            R=n//5; D=(0,.01,.02,.03,.05); L=[2*math.pi/b*d*n for d in D[1:]]; o=[]
            for m in (n,n+4): u=run(m,0,b,R,[],uniform=True)[0]; mean,G,s=run(m,t,b,R,L); o.append(np.array([mean-u]+[g-l*u for g,l in zip(G,L)]))
            print("RES b",b,"t",t,"n",n,"R",R,"| difference n+4 against n: mean %.1e"%(o[1]-o[0])[0],"| delta (label):"," ".join("%g(%.1f): %.1e"%(d,d*n,v) for d,v in zip(D[1:],(o[1]-o[0])[1:])),flush=True)
