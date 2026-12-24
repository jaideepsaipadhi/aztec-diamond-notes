# limit model: chord inequality g(y)-g(x) <= |y-x| (K = unit disc) for straight chords inside G, at parameters where (O) fails
import numpy as np
n=4000; u=np.arange(n)*2/n+1e-4; h=2/n
def run(e,u0):
    F=np.sin(3*np.pi*u)+e*np.cos(np.pi*(u-u0)); C=np.cos(2*np.pi*u); S=np.sin(2*np.pi*u); l=np.stack([C,S],1)
    d=lambda f,k=1: f if k==0 else d((np.roll(f,-1,0)-np.roll(f,1,0))/(2*h),k-1)
    L1,L2=d(l),d(l,2); F1,F2=d(F),d(F,2); det=L1[:,0]*L2[:,1]-L1[:,1]*L2[:,0]
    X=np.stack([(-F1*L2[:,1]+F2*L1[:,1])/det,(-F2*L1[:,0]+F1*L2[:,0])/det],1)   # boundary point for each u
    g=F+np.sum(X*l,1)
    def ingas(x):
        G=F[::4]+x[0]*C[::4]+x[1]*S[::4]; dd=np.roll(G,-1)-G; return ((np.roll(dd,1)>0)&(dd<=0)).sum()==3
    # keep boundary points that bound the gas region: a nearby inner point is gas
    idx=[i for i in range(0,n,10) if ingas(X[i]*0.995)]
    worst=-9; cnt=0
    for a in idx:
        for b in idx:
            if a==b: continue
            ok=all(ingas(X[a]+t*(X[b]-X[a])) for t in (.25,.5,.75))
            if not ok: continue
            cnt+=1; worst=max(worst,(g[b]-g[a])-np.linalg.norm(X[b]-X[a]))
    print("e",e,"u0",round(u0,3),"boundary pts",len(idx),"chords",cnt,"max of g(y)-g(x)-|y-x|: %.3e"%worst)
for e,u0 in ((0,0),(2.9,1/6),(2.99,1/6)): run(e,u0)
