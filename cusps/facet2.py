"""Why facet 2 failed. gap(X,Y) of facet i = (lowest max - highest min) of the action on oval i (the exponential rate). Precision check: the corner vertex may be moved along its side without changing Delta (exact)."""
import sys,itertools,numpy as np
sys.path.insert(0,'../crossing')
import scipy.sparse.linalg as sl
from genus2 import F2,Kf,PAR
from fock import K
from delta_genus2 import f,m,A,md
def gap(j,X,Y):
    u=f.c[j]+f.r[j]*np.exp(2j*np.pi*np.arange(400)/400); L=[np.log(np.abs(f.E(x,u))) for x in f.ang]; q=X*L[0]-Y*L[1]+(1-X)*L[2]-(1-Y)*L[3]; d=np.sign(np.roll(q,-1)-q); mx=q[(d<0)&(np.roll(d,1)>0)]; mn=q[(d>0)&(np.roll(d,1)<0)]
    return mx.min()-mn.max() if len(mx)>=2 else -1
best=[]
for j in (0,1):
    g=[(gap(j,X,Y),X,Y) for X in np.linspace(.02,.98,97) for Y in np.linspace(.02,.98,97)]; best.append(max(g))
print("best points (gap,X,Y):",[tuple(np.round(b,4)) for b in best],"gap at the faces used before:",[round(gap(0,.239,.44),4),round(gap(1,.572,.725),4)])
def deltas(n,faces,shift=0):
    M,W,B=K(Kf(f),n); lu=sl.splu(M.tocsc()); mid=2*(n//4+shift)+1; iw=2*(n//4+shift); cb={'L':B[1,mid],'R':B[2*n-1,mid]}; cw={'D':W[iw,2],'U':W[iw,2*n]}; N=M.shape[0]; e=np.eye(1)
    col={y:lu.solve(np.bincount([w],minlength=N).astype(float)) for y,w in cw.items()}; row={x:lu.solve(np.bincount([b],minlength=N).astype(float),'T') for x,b in cb.items()}; out={}; C=M.tocoo(); Wi={k:v for v,k in W.items()}; Bi={k:v for v,k in B.items()}
    for face in faces:
        i0,j0=face; ed=[(k,b,v,1 if Bi[b][0]>Wi[k][0] else -1) for k,b,v in zip(C.row,C.col,C.data) if min(Wi[k][0],Bi[b][0])==i0 and (Wi[k][1]+Bi[b][1])/2<j0]
        for x in cb:
            for y in cw: out[x+y,face]=sum(-s*row[x][k]*v*col[y][b] for k,b,v,s in ed)/col[y][cb[x]]
    return out
for n in (20,28,36,44,60,80):
    z=-f.t+n*(f.Aab[2]-f.Aab[1]); faces=[(int(round(2*n*b[1]))//2*2,int(round(2*n*b[2]))//2*2+1) for b in best]; o=deltas(n,faces); o2=deltas(n,faces,1); s=[]
    for i in (0,1): s.append((max(abs(md(v+(m(z-(A[k[0]]-A[k[1]]))-m(z))[i])) for (k,fa),v in o.items() if fa==faces[i]),max(abs(o[k]-o2[k]) for k in o if k[1]==faces[i])))
    print("n",n,"facet 1: error %.1e (precision %.0e) | facet 2: error %.1e (precision %.0e)"%(s[0]+s[1]),flush=True)
