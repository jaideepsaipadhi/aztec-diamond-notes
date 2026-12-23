"""Bad interface points (a gap of P'(x) on O_j inside Q_k(x)): the intersection P' n Q touches O_j in two intervals. Are the two intervals in ONE component of P'(x) n Q(y) on S_+ (then the twist factor is the same on both and the gas-type term cancels), or in two?
Levels: P' = {F_x<c+(x)+a} (just above the merger), Q={F_y>c-(y)-a}. y=x, and y at distance up to .3 on the same ray and off it."""
import sys
from localtop import *
from allrows_gaps import gaps
c=int(sys.argv[1]); tau,a,V=[(.4,(1.5,1.5,1.),[(.82,-.39,-.43),(-.39,.82,-.43)]),(.65,(1.5,1.5,1.),[(.81,-.47,-.34),(-.47,.81,-.34)]),(.4,(2.,1.75,1.25),[(.82,-.41,-.41),(-.35,.81,-.46)]),(.5,(1.375,1.375,1.),[(.81,-.34,-.47),(-.34,.81,-.47)])][c]
S=Lev(tau,a); graph(S); a_=np.array(a); ny=S.ny
def info(x):
    lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False)
    if not(abs(p2-lam)<abs(p1-lam) and p2-p1>.012): return None
    return lam,p1,(q2 if abs(q1-lam)<abs(q2-lam) else q1),[l for l in range(3) if l!=po],qo
def comps_and(A,B):
    f=(A&B).ravel(); e=S.E[f[S.E[:,0]]&f[S.E[:,1]]]; n=f.size; _,lab=connected_components(sp.coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(n,n)),directed=False); return np.where((A&B),lab.reshape(S.shape),-1)
def test(x,y,ix,iy,al):
    lam,cp,_,pair,_=ix; _,_,cm,_,k=iy; Fx,Fy=S.F(x),S.F(y); P=comp(S,Fx,cp+al,S.mark['p',pair[0]]); Q=comp(S,-Fy,-(cm-al),S.mark['q',k]); out=[]
    if not P[S.mark['p',pair[1]]]: return None
    L=None
    for j in (0,1):
        g=gaps(P[j,ny])
        if not g: continue
        for z in g:
            if Q[j,ny][z].all() and len(z)<S.nx-4:
                L=comps_and(P,Q) if L is None else L; l,r=L[j,ny,(z[0]-1)%S.nx],L[j,ny,(z[-1]+1)%S.nx]; out.append(int(l==r and l>=0))
    return out
rng=np.random.default_rng(4); diag=[];off=[];n=0
for v in V:
    v=np.array(v); v-=v.mean(); rm=(a_/abs(v)).min(); pts=[]
    for r in np.linspace(.35*rm,.75*rm,22):
        ix=info(r*v)
        if ix: pts.append((r*v,ix))
    n+=len(pts)
    for x,ix in pts:
        al=min(.012,(ix[0]-ix[1])*.6); t=test(x,x,ix,ix,al); diag+=t or []
        for y,iy in [pts[i] for i in rng.permutation(len(pts))[:4]]:
            if np.linalg.norm(x-y)>.02: off+=[(q,round(float(np.linalg.norm(x-y)),2)) for q in (test(x,y,ix,iy,al) or [])]
print("RES tau",tau,"a",a,"interface points",n,"| y=x: bad gaps",len(diag),"connected",sum(diag),"| y!=x on the same ray: bad gaps",len(off),"connected",sum(q for q,_ in off),"| distances of the unconnected",sorted(d for q,d in off if not q)[:8],flush=True)
