import numpy as np,itertools
from fock import *
f=F(.7,(0.,.22,.5,.81),.13); n=3; M,W,B=K(f,n); I=np.linalg.inv(M.toarray()); print("cond",np.linalg.cond(M.toarray()))
A=[f.a,f.b,f.g,f.b2]; m=64; ph=np.exp(2j*np.pi*(np.arange(m)+.5)/m)
circ=lambda c,r:(c+r*ph, r*ph/m)          # nodes, du/(2 pi i)
D=n*(f.g-f.b)
def om(b,w,Z,H):
    eb,ew=f.ex(*b,n),f.ex(*w,n); z,h=Z[0][:,None],H[0][None,:]
    v=f.th(-f.t+D+h-z)*f.th(f.t+h+f.d(*w))*f.th(-f.t+z-f.d(*b))/(f.E(z,h)*f.th(-f.t+D))
    for x,p,q in zip(A,eb,ew): v=v*f.E(x,h)**float(q)/f.E(x,z)**float(p)
    return (v*Z[1][:,None]*H[1][None,:]).sum()
def g1(b,w,c):
    eb,ew=f.ex(*b,n),f.ex(*w,n); u,du=circ(c,.05); v=f.th(f.t+u+f.d(*w))*f.th(-f.t+u-f.d(*b))
    for x,p,q in zip(A,eb,ew): v=v*f.E(x,u)**float(q-p)
    return (v*du).sum()
for cz,ch in itertools.product((f.a,f.g),(f.b,f.b2)):
    S=[]; 
    for b in B:
        for w in W: S.append((I[B[b],W[w]],om(b,w,circ(cz,.05),circ(ch,.05)),g1(b,w,f.a),g1(b,w,f.b),g1(b,w,f.g),g1(b,w,f.b2),b,w))
    res={}
    for k in S:
        found=None
        for s in (1,-1):
            for nm,x in (('0',0),('+a',k[2]),('-a',-k[2]),('+b',k[3]),('-b',-k[3]),('+g',k[4]),('-g',-k[4]),('+d',k[5]),('-d',-k[5])):
                if abs(k[0]-s*k[1]-x)<1e-7*(1+abs(k[0])): found=(s,nm) if found is None else found
        res.setdefault(found,0); res[found]+=1
    print("zeta round",cz,"eta round",ch,res)
