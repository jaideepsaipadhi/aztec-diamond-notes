"""First (C1_X) test at the liquid centre x = 0 (registered 01:15): vertical lines Re u = a near the poles q (zeta) and zeros p (eta) of e^{int omega},
lifted to the genus-2 cover by continuing root(u) along the line by continuity (no table). F = Re int omega. Report min/max on each line and the real period
(must be ~0, else the continuation is wrong). Prediction: a positive gap min_zeta - max_eta exists for SOME offsets (then the full test is worth building)."""
import sys,numpy as np
from szego2 import Sz,P6,Q6
S=Sz(.4,(1.5,1.5,1.),.1); g=S.g; c0=S.c0; print("c0",c0)
def line(a,M=20001):
    v=S.y0+np.linspace(0,S.tau,M); u=a+1j*v
    w=g.t1(u-c0)*g.t1(u-np.conj(c0)); r=np.sqrt(w)
    for k in range(1,M):                       # continuity of the root
        if abs(r[k]-r[k-1])>abs(r[k]+r[k-1]): r[k:]*=-1
    r*=np.sign(np.real(r[0]/S.root(np.array([u[0]]))[0]))
    om=S.om(u)/S.root(u)*r                     # same formula with the continued root
    I0=S.loc(np.array([u[0]]),S.om,S.Io)[0][0]
    I=I0+np.concatenate([[0],np.cumsum((om[1:]+om[:-1])/2*1j*np.diff(v))])
    return I.real, I[-1].real-I[0].real
for d in (.02,.06,.1,.15):
    zs=[line(q+d) for q in Q6]+[line(q-d) for q in Q6]; es=[line(p+d) for p in P6]+[line(p-d) for p in P6]
    print("offset %.2f"%d,"zeta mins",[round(z[0].min(),3) for z in zs],"eta maxs",[round(e[0].max(),3) for e in es],"max |real period| %.1e"%max(abs(z[1]) for z in zs+es))
# part 2: the bad pair (q = 5/6, p = 11/6, the branch point sits above p). Small offsets, and the best zeta loop in the clean strip (1/2, 7/6) by bottleneck.
print("small offsets: zeta at 5/6+-d, eta at 11/6+-d")
for d in (.001,.005,.01):
    print(" d %.3f zeta min %.4f eta max %.4f"%(d,min(line(5/6+d)[0].min(),line(5/6-d)[0].min()),max(line(11/6+d)[0].max(),line(11/6-d)[0].max())))
src=open('../hexproof/c1bent.py').read(); exec(src[src.index('def wraps'):src.index('def best')])
X=5/6+np.linspace(-.3,.3,60)+.0017; G=np.array([line(a,4001)[0][:-1] for a in X]); G=np.nan_to_num(G,nan=-99); print('column mins near centre',[round(G[i].min(),3) for i in (28,29,30,31)])
lo,hi=G.min(),G.max()
for _ in range(30):
    c=(lo+hi)/2
    if wraps(G>=c): lo=c
    else: hi=c
print("best zeta level in the strip round 5/6 (bottleneck): %.4f"%lo)
