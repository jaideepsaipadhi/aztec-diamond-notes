"""Same test as weight.py, but only rows that are really needed: R_j = routing rows of oval j, on the half of the hexagon that contains gas region j (sign of x.xs);
interface rows I. Reported separately: R_1 alone (all points; Lemma I says > 0), R_1 on its half, R_1+R_2 each on its half, all with I."""
import sys; sys.argv=[sys.argv[0]]+sys.argv[1:]
src=open('weight.py').read().split("for ty in (")[0]; exec(src)
XS=[(1.21,-1.21,0.),(1.67,-1.4,-.27),(1.15,-1.15,0.),(1.01,-1.01,0.)][int(sys.argv[1])]; XS=np.array(XS)
f=G+XS@L; s1=1 if ((f>np.roll(f,1))&(f>=np.roll(f,-1))).sum()==2 else -1
def run2(sel,r0=.15):
    R=[]
    for x,lam,cp,cm,mu,mi in P:
        h=0 if s1*(x@XS)>0 else 1
        if 'I' in sel and lam>cp+.06: u=min([lam]+[v for v in mu if v>cp+.03]); R.append((x,u,cm,[v<u for v in mi],[v>cm for v in mu]))
        for j in (0,1):
            if ('A%d'%j in sel or ('H%d'%j in sel and h==j)) and mu[j]>cp+.06 and mi[j]<cp: R.append((x,mu[j],cm,[j==0,j==1],[v>cm for v in mu]))
    X=np.array([r[0] for r in R]); u=np.array([r[1] for r in R]); cm=np.array([r[2] for r in R]); T=np.array([r[3] for r in R]); Q=np.array([r[4] for r in R])
    W=u[:,None]-cm[None,:]; nu=((X[None]-X[:,None])@L).min(-1); both=(T[:,None,:]&Q[None,:,:]).any(-1)&(np.linalg.norm(X[:,None]-X[None],axis=-1)>r0)
    return len(R),(u-cm).min(),mcm(np.where(both,np.minimum(W,-nu),W))
for nm,sel in (('oval 1 alone, all points',('A0',)),('oval 2 alone, all points',('A1',)),('both ovals, each on its half',('H0','H1')),('interfaces',('I',)),('all',('H0','H1','I'))): print("RES tau",tau,"a",a,nm,"n %d gap %.3f min cycle mean %.4f"%run2(sel),flush=True)
sw=[(np.round(x,2),j) for x,lam,cp,cm,mu,mi in P for j in (0,1) if mu[j]<cp-.05]; print("RES swallowed",len(sw),"of",len(P),"; on the own half:",sum((s1*(x@XS)>0)==(j==0) for x,j in sw))
