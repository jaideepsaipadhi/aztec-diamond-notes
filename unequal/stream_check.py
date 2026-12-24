# New window proof (Aztec, two-periodic, lam=0): m = larger minimum, M = smaller maximum of V_z on the inner oval.
# (first version did not require the segments to stay in the gas region, which has cusps: ratios up to 1.018)
# Check on straight segments in the gas region: E0=(m+M)/2 satisfies E0(z')-E0(z) < H(z'-z) strictly inside, and m=M on the boundary (m-M -> 0).
import numpy as np
def lE(p,b,N=2400):
    u=np.arange(N)/N; s=sum((-1)**k*2*np.exp(-np.pi*b*(k+.5)**2)*np.sin((2*k+1)*np.pi*(u-p+.5j*b)) for k in range(14)); return np.log(abs(s))
for b in (.3,.5):
    L=[lE(p,b) for p in (0,.25,.5,.75)]; a=(L[0]-L[2])/2; c=-(L[1]-L[3])/2; V0=(L[0]+L[2]-L[1]-L[3])/2
    def mM(x,y):
        V=V0+x*a+y*c; d=np.roll(V,-1)-V; up=(np.roll(d,1)>0)&(d<=0); dn=(np.roll(d,1)<0)&(d>=0)
        return (V[dn].max(),V[up].min()) if up.sum()==2 and dn.sum()==2 else None
    g=np.linspace(-1,1,161); P={(i,j):mM(g[i],g[j]) for i in range(161) for j in range(161)}; P={k:v for k,v in P.items() if v}
    gap=min(M-m for m,M in P.values()); rng=np.random.default_rng(1); K=list(P); worst=-9; w2=-9; cnt=0
    H=lambda x,y:max((x*a+y*c).max(),0)
    for _ in range(40000):
        k,q=K[rng.integers(len(K))],K[rng.integers(len(K))]
        if k==q or not all((round(k[0]+t*(q[0]-k[0])),round(k[1]+t*(q[1]-k[1]))) in P for t in np.linspace(0,1,41)): continue
        cnt+=1
        dx,dy=g[q[0]]-g[k[0]],g[q[1]]-g[k[1]]; h=(dx*a+dy*c).max(); r=(sum(P[q])-sum(P[k]))/2/h; worst=max(worst,r); w2=max(w2,(P[q][0]-P[k][0])/h)
    print("b",b,"gas points",len(P),"segments inside",cnt,"| smallest M-m %.1e"%gap,"| max of (E0(z')-E0(z))/H(z'-z): %.4f"%worst,"| same for m alone: %.4f"%w2)
