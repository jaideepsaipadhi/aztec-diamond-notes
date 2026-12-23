import numpy as np
def gaps(b):   # circular components of ~b
    if b.all(): return []
    if not b.any(): return None
    N=len(b); s=int(np.argmax(b)); o=[];cur=[]
    for t in range(N):
        i=(s+t)%N
        if not b[i]: cur.append(i)
        elif cur: o.append(cur);cur=[]
    if cur:o.append(cur)
    return o

