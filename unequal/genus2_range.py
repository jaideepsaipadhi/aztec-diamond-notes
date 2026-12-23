"""Holes of the amoeba of the 2x3 model and the line tension bound for a box of side s in face coordinates: l_r = s (w1+w2), w = widths of the hole in the directions of the box sides."""
import sys,numpy as np; sys.path.insert(0,'../code'); from bn_frame import bn_K
al,be,ga=np.load('../code/bn23_t20_weights.npy'); k,l=2,3
def winding(x,y,m=48):   # slopes (winding numbers) of P on the torus |z|=e^x,|w|=e^y; hole <=> no zero
    t=np.exp(2j*np.pi*np.arange(m)/m); D=np.array([[np.linalg.det(bn_K(np.exp(x)*a,np.exp(y)*b,al,be,ga,k,l)) for b in t] for a in t]); a=np.angle(np.roll(D,-1,0)/D); b=np.angle(np.roll(D,-1,1)/D); s1=a.sum(0)/2/np.pi; s2=b.sum(1)/2/np.pi
    return (round(s1[0]),round(s2[0]),np.ptp(s1)<.5 and np.ptp(s2)<.5)
G={}
X=np.arange(-3,3.01,.1)
for x in X:
    for y in X:
        p,q,ok=winding(x,y)
        if ok: G.setdefault((p,q),[]).append((x,y))
for key,v in sorted(G.items()):
    v=np.array(v); f1,f2=v@np.array([1/6,1/4]),v@np.array([-1/6,1/4]); edge=(abs(v)>2.95).any()
    print("slope",key,"points",len(v),"unbounded" if edge else "HOLE x %.1f..%.1f y %.1f..%.1f w1 %.3f w2 %.3f -> l_r = %.3f per unit side"%(*np.r_[v.min(0),v.max(0)][[0,2,1,3]],np.ptp(f1),np.ptp(f2),np.ptp(f1)+np.ptp(f2)))
