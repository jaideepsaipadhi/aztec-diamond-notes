"""At the gas centre x* and -x*: position of lam=F_x(c0) relative to c-=max nu, c+=min mu. A p-interface can run through the gas region iff lam>c+, a q-interface iff lam<c-.
Also over the whole gas region of each oval (grid of points around x*)."""
from localtop import *
CASES=[(.4,(1.5,1.5,1.),(1.21,-1.21,0.)),(.5,(1.5,1.5,1.),None),(.65,(1.5,1.5,1.),None),(.4,(2.,1.75,1.25),None),(.4,(2.5,2.,1.5),None),(.5,(1.375,1.375,1.),None)]
for tau,a,xs in CASES:
    S=Lev(tau,a); graph(S); a_=np.array(a); L=S.l[:,-1,:]; G=S.G[-1]; r=[]; n=0
    for p in np.linspace(-1,1,61):
        for q in np.linspace(-1,1,61):
            x=np.array([p*a[0],q*a[1],-p*a[0]-q*a[1]])
            if abs(x[2])>=a[2]: continue
            for j,sg in ((0,1),(1,-1)):
                f=sg*G+x@L; mx=f[(f>np.roll(f,1))&(f>=np.roll(f,-1))]; mn=f[(f<np.roll(f,1))&(f<=np.roll(f,-1))]
                if len(mx)==2: lam=float(np.mean([S.F(x)[0][S.jc,0],S.F(x)[1][S.jc,0]])); r.append((j,mx.min()-mn.max(),lam-mx.min(),mn.max()-lam,*x))
    r=np.array(r)
    for j in (0,1):
        q=r[r[:,0]==j]; k=q[:,1].argmax(); print("RES tau",tau,"a",a,"oval",j+1,"gas points",len(q),"| centre x*",np.round(q[k,4:],2),"gap %.3f"%q[k,1],"lam-c+ %.3f, c--lam %.3f"%(q[k,2],q[k,3]),"| over the region: min(lam-c+) %.3f, min(c--lam) %.3f"%(q[:,2].min(),q[:,3].min()),flush=True)
