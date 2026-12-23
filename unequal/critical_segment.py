"""Shapes exactly at the threshold (lowest maximum of F = 0, by bisection in a_3). Chords in the gas region with the largest (c(y)-c(x)-d)/|x-y|: expected value 0, only for the pair (th, th+1), whose boundary points are T and -T on the line x.l'(th) = 0 through the centre.
Second part: loop of steepest ascent of F from th: does it reach the outer oval at a q, and how far does Re u move; D = det(1+M) for growing N with F(th) = -log N."""
from onegas_weight2 import *
def low(a,tau): F,l,D=tab(a,tau,2400); m=(F>np.roll(F,1))&(F>=np.roll(F,-1)); i=np.where(m)[0]; k=i[F[i].argmin()]; return F[k],k*2/2400,len(i)
rng=np.random.default_rng(5)
for tau,a1,a2 in ((.3,1,1),(.3,1,.85),(.3,1,.7),(.6,1,.95),(.6,1,.88),(.9,1,.97)):
    lo,hi=.3,a2
    for _ in range(40):
        m=(lo+hi)/2; v=low((a1,a2,m),tau); lo,hi=(lo,m) if v[0]>0 and v[2]==3 else (m,hi)
    a=(a1,a2,hi); f,th,_=low(a,tau); F,l,D=tab(a,tau); n=len(F); l1,l2=l[0]-l[2],l[1]-l[2]; F1,F2=D(F),D(D(F)); A1,A2,B1,B2=D(l1),D(l2),D(D(l1)),D(D(l2)); det=A1*B2-A2*B1; x=(-F1*B2+A2*F2)/det; y=(-A1*F2+B1*F1)/det; c=F+x*l1+y*l2; L=np.stack([l1,l2],1)[:n//2]; Z=np.stack([x,y],1); k=int(round(th*n/2))%n; T,T2=Z[k],Z[(k+n//2)%n]; e=[]
    for p,q in ((k,(k+n//2)%n),((k+n//2)%n,k)): e.append((c[q]-c[p]-((Z[q]-Z[p])@L.T).max())/np.hypot(*(Z[q]-Z[p])))
    # competitors away from this pair
    i=rng.integers(0,n,80000); j=rng.integers(0,n,80000); dist=lambda u,v:np.minimum((u-v)%n,(v-u)%n)*2/n; dx=Z[j]-Z[i]; ln=np.hypot(*dx.T); kk=k if e[0]>e[1] else (k+n//2)%n; far=(ln>.1)&((dist(i,kk)>.08)|(dist(j,(kk+n//2)%n)>.08)); i,j,dx,ln=i[far],j[far],dx[far],ln[far]; r=(c[j]-c[i]-(dx@L.T).max(1))/ln; o=np.argsort(-r); w=None
    for k0 in range(0,20000,1000):
        o_=o[k0:k0+1000]; s=np.linspace(.04,.96,9); g=(crit_count(F,l1,l2,(Z[i[o_]][:,None]+s[None,:,None]*dx[o_][:,None]).reshape(-1,2))==3).reshape(-1,9).all(1)
        ii=np.where(g)[0]
        if len(ii): ss=np.concatenate([np.geomspace(.002,.04,20),np.linspace(.05,.95,60),1-np.geomspace(.04,.002,20)]); ok=np.array([(crit_count(F,l1,l2,Z[i[o_[v]]]+ss[:,None]*dx[o_[v]])==3).all() for v in ii]); g[:]=False; g[ii[ok]]=True
        if g.any(): q=o_[np.argmax(g)]; w=(r[q],i[q]*2/n,j[q]*2/n,ln[q]); break
    print("tau",tau,"a",np.round(a,4),"th %.3f"%th,"| T + (-T): %.0e"%np.hypot(*(T+T2)),"| pair (th,th+1): %.1e / %.1e"%tuple(sorted(e)[::-1]),"length %.2f"%np.hypot(*(T-T2)),"| best other chord inside: %.1e (%.2f -> %.2f, length %.2f)"%w,flush=True)
