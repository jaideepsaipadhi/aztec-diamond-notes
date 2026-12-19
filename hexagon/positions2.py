import numpy as np
from unb import trace
from scipy.integrate import quad
def positions2(W):
    wh,wv=np.load(W+'.npy'); d,A=trace(wh,wv); I=[a['I'] for a in A]
    seq=[(15,+1),(18,+1),(0,+1),(1,-1),(17,-1),(16,+1),(2,+1),(3,+1),(4,+1),(5,+1),(6,+1),(7,+1),(10,+1),(11,-1),(8,-1),(9,+1),(12,+1),(13,+1),(14,+1)]
    pos=0; joints=[]
    for i,s in seq:
        a=A[i]; start=(a['a'] if s>0 else a['b']); end=(a['b'] if s>0 else a['a'])
        pos+=s*I[i]; joints.append((end,pos))
    # branch-point joints on unbounded oval (exclude zmax/zmin which give R1/R3 passes)
    br=d['br']; pts={}
    for z,p in joints:
        for b in br:
            if np.isfinite(z) and abs(z-b)<1e-9*max(1,abs(b)): pts.setdefault('B%.4g'%b,[]).append(p)
    # R3: the 'other' branch at zmin: start of arc 14 -> position = cycle - I14
    pts['R3']=[pos-I[14]]
    # B3 on bounded oval relative to B1: D(zmin)
    rr,Pl,c,pair=d['rr'],d['Pl'],d['c'],d['pair']
    DB3=c*quad(lambda u:1/Pl(u,rr(u)[pair[0]]),d['zmin'],d['zmax'],limit=500)[0]
    return d,joints,pts,DB3
if __name__=='__main__':
    for W in ('hexw2','hexw','hexw7'):
        d,j,p,DB3=positions2(W); print(W,{k:np.round(v,5) for k,v in p.items()},"DB3",round(DB3,5))
