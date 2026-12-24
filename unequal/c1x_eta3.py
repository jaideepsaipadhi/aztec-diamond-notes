"""SHEET-0 ONLY variant (registered 01:35): loops may not cross the cut (those edges removed), so they stay in the class of the vertical lines on one side of the cut. Class-safe.
(C1_X) at x = 0, family 2, eta side with the branch cut (registered 01:25). Two-sheet grid on the strip |Re u - 11/6| < 1/3 (u mod 2), v in [y0, y0+tau).
Sheet 0: columns continued vertically from the table line (as c1x_centre). Sheet 1 = deck image: F1 = 2 F(c0) - F0 (omega -> -omega, F equal at the branch point).
Cut: horizontal neighbours straddling Re u = Re c0 at heights between c0 and conj(c0)+i tau (the segment through v = tau/2) change sheet.
Best eta level = min over closed loops winding once in v (any sheets, closed on X) of max F. Prediction: if it is < -.321 (best zeta), (C1_X) holds at x = 0 for this pair."""
import sys,numpy as np
from collections import deque
exec(open('c1x_centre.py').read().split("for d in (.02")[0])
a0=11/6; nx,nv=60,800
X=a0+np.linspace(-.3,.3,nx)+.0017; V=S.y0+np.arange(nv)*S.tau/nv
F0=np.array([line(a,nv+1)[0][:-1] for a in X]); F0=np.nan_to_num(F0,nan=99.)
# F at the branch point: continue up the column nearest Re c0 to Im c0
ic=np.argmin(abs(X-(c0.real%2))); jc=np.argmin(abs(V-c0.imag)); Fc=F0[ic,jc]
F1=2*Fc-F0
cutlo,cuthi=c0.imag,S.tau-c0.imag
xr=c0.real%2
def nbrs(s,i,j):
    for di,dj in ((1,0),(-1,0),(0,1),(0,-1)):
        ii=i+di
        if ii<0 or ii>=nx: continue
        jj=j+dj; vv=V[jj%nv]; ss=s
        if di!=0 and (min(X[i],X[ii])<xr<max(X[i],X[ii])) and cutlo<vv<cuthi: continue
        yield ss,ii,jj
def wraps2(c):
    G=[F0<=c,F1<=c]; lift={}
    for s0 in (0,):
        for i0 in range(nx):
            for j0 in range(nv):
                if not G[s0][i0,j0] or (s0,i0,j0) in lift: continue
                lift[(s0,i0,j0)]=j0; dq=deque([(s0,i0,j0)])
                while dq:
                    s,i,jl=dq.popleft()
                    for ss,ii,jj in nbrs(s,i,jl%nv if False else jl):
                        key=(ss,ii,jj%nv)
                        if not G[ss][ii,jj%nv]: continue
                        if key not in lift: lift[key]=jj; dq.append((ss,ii,jj))
                        elif lift[key]!=jj: return True
    return False
lo,hi=-3.,3.
for _ in range(22):
    c=(lo+hi)/2
    if wraps2(c): hi=c
    else: lo=c
print("F(c0) %.4f | best eta level, sheet 0, cut as a barrier: %.4f  vs best zeta -0.321"%(Fc,hi))
