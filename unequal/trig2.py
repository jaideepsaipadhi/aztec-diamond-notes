# limit model for near-regular hexagons: f = sin 3pi u + e cos(pi(u-u0)) + x.(cos 2pi u, sin 2pi u). (S): six sign changes at x=0. Min cusp gap over (e,u0).
import numpy as np
n=3000; u=np.arange(n)*2/n+1.3e-4; h=2/n
l=np.stack([np.cos(2*np.pi*u),np.sin(2*np.pi*u)],1)
d=lambda f,k=1: f if k==0 else d((np.roll(f,-1,0)-np.roll(f,1,0))/(2*h),k-1)
L1,L2=d(l),d(l,2)
def gaps(e,u0):
    F=np.sin(3*np.pi*u)+e*np.cos(np.pi*(u-u0))
    if int((np.sign(F)!=np.sign(np.roll(F,1))).sum())!=6: return None
    F1,F2=d(F),d(F,2); det=L1[:,0]*L2[:,1]-L1[:,1]*L2[:,0]
    X=np.stack([(-F1*L2[:,1]+F2*L1[:,1])/det,(-F2*L1[:,0]+F1*L2[:,0])/det],1)
    sp=np.linalg.norm(d(X),axis=1); cus=[i for i in range(n) if sp[i]<sp[i-1] and sp[i]<sp[(i+1)%n] and sp[i]<.3*np.median(sp)]
    out=[]
    for i in cus:
        G=F+l@X[i]; dd=np.roll(G,-1)-G; mn=np.where((np.roll(dd,1)<0)&(dd>=0))[0]; mx=np.where((np.roll(dd,1)>0)&(dd<=0))[0]
        dist=lambda j:min(abs(j-i),n-abs(j-i))
        if len(mn)+len(mx)<3: continue
        if dist(min(mn,key=dist))<dist(min(mx,key=dist)): o=[j for j in mn if dist(j)>15]; out.append(G[i]-G[o].min() if o else np.nan)
        else: o=[j for j in mx if dist(j)>15]; out.append(G[o].max()-G[i] if o else np.nan)
    return len(cus),np.nanmin(out)
for e in (0,.2,.4,.6,.8,.9,.95):
    r=[gaps(e,u0) for u0 in np.linspace(0,1/3,7)]
    print("e",e,[(c,round(g,4)) if c else None for c,g in [x if x else (0,0) for x in r]])
print("edge:")
for e in (.98,.995,1.0,1.02,1.05):
    r=[gaps(e,u0) for u0 in np.linspace(0,1/3,7)]
    print("e",e,[(c,round(float(g),3)) if x else None for x in r for c,g in [x if x else (0,0)]])
print("scan to the end of (S):")
for u0 in (0,1/12,1/6):
    last=None
    for e in np.arange(1,4,.05):
        r=gaps(e,u0)
        if r is None: break
        last=(round(e,2),r[0],round(float(r[1]),3))
    print("u0 %.3f last e with (S), cusps, gap:"%u0,last)
