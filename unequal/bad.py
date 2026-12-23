"""Which interface rows really carry a gas-type local term with the twist?  P'(x) = merged component of p_i,p_j at level u(x)-, Q(y) = component of q_k above c-(y).
If P' and Q meet near O_j in one piece, one branch factor: Lemma H, no term. Two pieces (factor 1 and e^l): exactly when a gap of P' on O_j lies inside Q.  bad(x,y,j) = that.
Output: how many interface points are bad with themselves; minimal cycle mean with only the bad pairs (|x-y|>r0) as local constraints."""
from localtop import *
def mcm(W):
    n=len(W); D=np.zeros(n); H=[D]
    for k in range(n): D=(D[:,None]+W).min(0); H.append(D)
    H=np.array(H); k=np.arange(n)[:,None]; return ((H[n]-H[:n])/(n-k)).max(0).min()
import sys,pickle
CASES=[(.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.)),(.5,(1.375,1.375,1.))]
c=int(sys.argv[1]); tau,a=CASES[c]; n=int(sys.argv[2]); rng=np.random.default_rng(11); S=Lev(tau,a); graph(S); a_=np.array(a); L=S.l[:,-1,:]; G=S.G[-1]; ny=S.ny; R=[]; tr=0
while len(R)<n:
    tr+=1; x=rng.uniform(-1,1,2)*a_[:2]; x=np.array([x[0],x[1],-x.sum()])
    if abs(x[2])>a_[2]*.97 or np.linalg.norm(x)<.25: continue
    lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False)
    if not(abs(p2-lam)<abs(p1-lam) and p2-p1>.1): continue
    cp=p1; cm=q2 if abs(q1-lam)<abs(q2-lam) else q1; F=S.F(x); mu=[F[j][-1].max() for j in (0,1)]; mi=[F[j][-1].min() for j in (0,1)]
    u=min([lam]+[v for v in mu if v>cp+.03]); pair=[l for l in range(3) if l!=po]
    if u-cp<.05: continue
    Pc=comp(S,F,u-.02,S.mark['p',pair[0]]); Q=comp(S,-F,-(cm+.02),S.mark['q',qo]); R.append((x,lam,u,cp,cm,mu,mi,pair,qo,Pc[:,ny,:].copy(),Q[:,ny,:].copy()))
def gaps(b):   # circular components of ~b
    if b.all(): return []
    if not b.any(): return None
    N=len(b); s=int(np.argmax(b)); o=[];cur=[]
    for t in range(N):
        i=(s+t)%N
        if not b[i]: cur.append(i)
        elif cur: o.append(cur);cur=[]
    if cur:o.append(cur)
    return o
X=np.array([r[0] for r in R]); N=len(R); bad=np.zeros((N,N,2),bool)
for i,r in enumerate(R):
    for j in (0,1):
        g=gaps(r[9][j])
        if not g: continue
        for k,s in enumerate(R): bad[i,k,j]=any(s[10][j][q].all() for q in g)
u=np.array([r[2] for r in R]); cm=np.array([r[4] for r in R]); W=u[:,None]-cm[None]; nu=((X[None]-X[:,None])@L).min(-1); dist=np.linalg.norm(X[:,None]-X[None],axis=-1); B=bad.any(-1)
same=np.array([[r[7]==s[7] for s in R] for r in R])
print("RES tau",tau,"a",a,"interface points",N,"of",tr,"| touching a hole:",sum(any(r[9][j].any() and not r[9][j].all() for j in (0,1)) for r in R),"| bad with itself",int(np.diag(B).sum()),"| bad pairs: same pair of charts %d/%d, different %d/%d"%((B&same).sum(),same.sum(),(B&~same).sum(),(~same).sum()))
for r0 in (0.,.15,.3): print("RES    r0",r0,"min cycle mean %.4f"%mcm(np.where(B&(dist>r0),np.minimum(W,-nu),W)),"min gap %.4f"%np.diag(W).min())
g=~np.diag(B); print("RES    only points not bad with themselves:",g.sum(),"cells",{str(p):int(sum(1 for i in range(N) if g[i] and R[i][7]==p)) for p in ([0,1],[0,2],[1,2])},"bad pairs among them",int(B[np.ix_(g,g)].sum()),"min cycle mean %.4f"%mcm(np.where(B&(dist>0),np.minimum(W,-nu),W)[np.ix_(g,g)]))
for i in np.where(np.diag(B))[0][:12]: print("RES      self-bad x",np.round(X[i],2),"pair",R[i][7],"k",R[i][8],"gas?" ,R[i][3]-R[i][4]>.05,"oval",[j+1 for j in (0,1) if bad[i,i,j]],"u-c+ %.2f"%(R[i][2]-R[i][3]))
pickle.dump((R,bad),open('/tmp/bad%d.pkl'%c,'wb'))
