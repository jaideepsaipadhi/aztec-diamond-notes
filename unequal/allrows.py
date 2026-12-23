"""All error rows of the twisted matrix together, with only the local terms that can really occur.
Rows: I (interface points from bad.py) and R_j (routing points of hole j on its half: max mu_j of O_j above c+). Columns: the same points; chart k: the isolated q, or EVERY allowed k if lam<c- (worst case).
Gas-type local term (x,y,j): I: a gap of P'(x) on O_j inside Q_k(y); R_j: the maximum point of F_x on O_j inside Q_k(y).  r0: two copies of the lines. One weight for all rows exists iff the minimal cycle mean is > 0."""
from localtop import *
def mcm(W):
    n=len(W); D=np.zeros(n); H=[D]
    for k in range(n): D=(D[:,None]+W).min(0); H.append(D)
    H=np.array(H); k=np.arange(n)[:,None]; return ((H[n]-H[:n])/(n-k)).max(0).min()
import sys,pickle
CASES=[(.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.)),(.5,(1.375,1.375,1.))]
c=int(sys.argv[1]); tau,a=CASES[c]; n=int(sys.argv[2])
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

S=Lev(tau,a); graph(S); a_=np.array(a)
RI,_=pickle.load(open('/tmp/bad%d.pkl'%c,'rb')); XS=np.array([(1.21,-1.21,0.),(1.67,-1.4,-.27),(1.15,-1.15,0.),(1.01,-1.01,0.)][c]); f=G+XS@L if 0 else S.G[-1]+XS@S.l[:,-1,:]
two=lambda f:((f>np.roll(f,1))&(f>=np.roll(f,-1))).sum()==2
s1=1 if two(f) else -1; ny=S.ny; rng=np.random.default_rng(21); P=[]
for r in RI: P.append(dict(x=r[0],u=r[2],cm=r[4],t='I',Q=[r[10]],g=[gaps(r[9][j]) or [] for j in (0,1)]))
m_=0
while m_<n:
    x=rng.uniform(-1,1,2)*a_[:2]; x=np.array([x[0],x[1],-x.sum()])
    if abs(x[2])>a_[2]*.97 or np.linalg.norm(x)<.25: continue
    j=0 if s1*(x@XS)>0 else 1; lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False); cp=p2 if abs(p1-lam)<abs(p2-lam) else p1; cm=q2 if abs(q1-lam)<abs(q2-lam) else q1; F=S.F(x); o=F[j][-1]; mu=o.max()
    if mu<cp+.06 or o.min()>cp: continue
    ks=[0,1,2] if lam<cm-.05 else [qo]; g=[[],[]]; g[j]=[[int(o.argmax())]]; P.append(dict(x=x,u=mu,cm=cm,t='R%d'%(j+1),Q=[comp(S,-F,-(cm+.02),S.mark['q',k])[:,ny,:].copy() for k in ks],g=g)); m_+=1
X=np.array([p['x'] for p in P]); u=np.array([p['u'] for p in P]); cm=np.array([p['cm'] for p in P]); T=np.array([p['t'] for p in P]); N=len(P); B=np.zeros((N,N),bool)
for i,p in enumerate(P):
    for k,q in enumerate(P): B[i,k]=any(Qk[j][z].all() for Qk in q['Q'] for j in (0,1) for z in p['g'][j])
W=u[:,None]-cm[None]; nu=((X[None]-X[:,None])@S.l[:,-1,:]).min(-1); dist=np.linalg.norm(X[:,None]-X[None],axis=-1); tn=['I','R1','R2']
print("RES tau",tau,"a",a,"rows",{t:int((T==t).sum()) for t in tn},"| fraction of pairs with a local term, row type -> column type:",{r+'->'+c_:round(float(B[np.ix_(T==r,T==c_)].mean()),2) for r in tn for c_ in tn if (T==r).any() and (T==c_).any()})
for nm,sel in (('all',T!=''),('R1+R2',T!='I'),('I+R1',T!='R2'),('I+R2',T!='R1')): print("RES    ",nm,"gap %.4f, min cycle mean r0=.15: %.4f, r0=.3: %.4f"%((np.diag(W)[sel].min(),)+tuple(mcm(np.where(B&(dist>r0),np.minimum(W,-nu),W)[np.ix_(sel,sel)]) for r0 in (.15,.3))),flush=True)
