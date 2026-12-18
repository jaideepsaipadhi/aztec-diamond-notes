import numpy as np, itertools
from hex_lgv import mean_occ
rng=np.random.default_rng(1); wh=np.exp(rng.normal(0,.5,(3,3))); wv=np.exp(rng.normal(0,.5,(3,3)))
a=b=c=3; W=b+c
def paths(i):
    for ds in itertools.combinations(range(W),c):
        pts=[(0,i)]; w=1.0; y=i
        for x in range(W):
            if x in ds: w*=wv[x%3][y%3]; y+=1
            else: w*=wh[x%3][y%3]
            pts.append((x+1,y))
        yield pts,w
P=[list(paths(i)) for i in range(a)]
Z=0; occ=0; target=(3,3)
for combo in itertools.product(*P):
    sets=[set(p) for p,_ in combo]
    if any(sets[i]&sets[j] for i in range(a) for j in range(i+1,a)): continue
    w=np.prod([ww for _,ww in combo]); Z+=w
    if any(target in s for s in sets): occ+=w
print("brute",occ/Z, "lgv",mean_occ(a,b,c,wh,wv,lambda X,Y:1 if (X,Y)==target else 0))
