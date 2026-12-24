"""Aztec, genus 1. (1) Along an arc of the boundary of the gas region between cusps the increment of g equals the H-length of the arc (one orientation). (2) In the gas region: all minima below all maxima; smallest gap by distance from the edge."""
import sys; sys.argv=['x']
from windowR import *
for b in (.3,.5):
    x,y,g,VX,VY=boundary(b,0.); dx,dy,dg=np.diff(x),np.diff(y),np.diff(g); H=np.array([(-(a*VX+c*VY)).max() for a,c in zip(dx,dy)]); Hm=np.array([((a*VX+c*VY)).max() for a,c in zip(dx,dy)])
    r=np.minimum(abs(dg-H),abs(-dg-Hm))/np.maximum(abs(dg),1e-9); print("b",b,"| boundary arcs: relative difference between |increment of g| and H-length: median %.1e, 99%% %.1e"%(np.median(r),np.quantile(r,.99)))
    V0,VX,VY,f0,fx,fy=setup(b)[:6]; rng=np.random.default_rng(1); gaps=[]
    for _ in range(20000):
        a,c=rng.uniform(-.8,.8,2); f=f0-a*fx-c*fy; s=np.sign(f); up=np.where((s>0)&(np.roll(s,-1)<0))[0]; dn=np.where((s<0)&(np.roll(s,-1)>0))[0]
        if len(up)==2 and len(dn)==2: V=V0-a*VX-c*VY; gaps.append(V[up].min()-V[dn].max())
    print("   gas points",len(gaps),"smallest (min of maxima - max of minima) %.2e"%min(gaps))
