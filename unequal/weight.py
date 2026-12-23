"""Is there ONE weight phi for all error rows once local gas-type terms e^{N nu(x,y)} are allowed at distance > r0 (two copies of every line)?
nu(x,y) = min over the inner oval of sum (y-x)_l log|E(al_l,.)|, d=-nu.
Constraints for rows x, columns y (all sampled admissible line points):  phi(x)-phi(y) < u(x)-c-(y)  (double part);  phi(x)-phi(y) < d(x,y)  (gas-type local part, if P'(x) and Q(y) touch the same oval, |x-y|>r0).
u(x) = next level = min(lam, max over O_j for the ovals with max > c+), points with lam>c+ only (interfaces).  R: routing points: u = that max only, any point with max>c+.
Feasible iff the minimal cycle mean is > 0 (Karp). Printed: minimal cycle mean with and without the local constraints."""
from localtop import *
import sys
def mcm(W):
    n=len(W); D=np.zeros(n); H=[D]
    for k in range(n): D=(D[:,None]+W).min(0); H.append(D)
    H=np.array(H); k=np.arange(n)[:,None]; return ((H[n]-H[:n])/(n-k)).max(0).min()
CASES=[(.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.)),(.5,(1.375,1.375,1.))]
tau,a=CASES[int(sys.argv[1])]; n=int(sys.argv[2]); rng=np.random.default_rng(5); S=Lev(tau,a); graph(S); a_=np.array(a); L=S.l[:,-1,:]; G=S.G[-1]; P=[]
while len(P)<n:
    x=rng.uniform(-1,1,2)*a_[:2]; x=np.array([x[0],x[1],-x.sum()])
    if abs(x[2])>a_[2]*.97 or np.linalg.norm(x)<.25 or abs(x[0])>.97*a_[0]: continue
    lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False); cp=p2 if abs(p1-lam)<abs(p2-lam) else p1; cm=q2 if abs(q1-lam)<abs(q2-lam) else q1
    f=[G+x@L,-G+x@L]; mu=[v.max() for v in f]; mi=[v.min() for v in f]
    P.append((x,lam,min(cp,9),cm,mu,mi))
def run(types,r0,loc=True):
    R=[]
    for x,lam,cp,cm,mu,mi in P:
        if 'I' in types and lam>cp+.06:
            u=min([lam]+[v for v in mu if v>cp+.03]); R.append((x,u,cm,[v<u for v in mi],[v>cm for v in mu]))
        if 'R' in types:
            for j in (0,1):
                if mu[j]>cp+.06 and mi[j]<cp: R.append((x,mu[j],cm,[mi[0]<cp and j==0,mi[1]<cp and j==1],[v>cm for v in mu]))
    X=np.array([r[0] for r in R]); u=np.array([r[1] for r in R]); cm=np.array([r[2] for r in R]); T=np.array([r[3] for r in R]); Q=np.array([r[4] for r in R])
    W=u[:,None]-cm[None,:]; nu=((X[None]-X[:,None])@L).min(-1); both=(T[:,None,:]&Q[None,:,:]).any(-1); far=np.linalg.norm(X[:,None]-X[None],axis=-1)>r0
    off=~np.eye(len(X),dtype=bool); W2=np.where(both&far,np.minimum(W,-nu),W) if loc else W
    return len(R),(u-cm).min(),mcm(W2.T if False else W2),(-nu)[off].min()
for ty in ('I','R','IR'): 
    for r0 in (.15,.3): k,g,v,dm=run(ty,r0); print("RES tau",tau,"a",a,"rows",ty,"r0",r0,"n",k,"smallest gap u-c- %.3f"%g,"| min cycle mean, double part only %.3f"%run(ty,r0,False)[2],", with local terms %.4f"%v,"| min d %.4f"%dm,flush=True)
