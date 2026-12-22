"""Law of the height at the centre face of A from det K_phi / det K_0, against P(k) ~ exp(-pi (k+z)^2/T), z = +-(t - n(g-B1)) mod 1."""
import numpy as np
from fock import *
from aztec import P
def law(f,n,N=11):
    c=[]
    for m in range(N):
        M,_,_=K(f,n,2*np.pi*m/N,(n if n%2==0 else n-1,n+.5)) if m else K(f,n); s,l=np.linalg.slogdet(np.delete(M.toarray(),[],0)); c.append((s,l))
    phi=np.array([s/c[0][0]*np.exp(l-c[0][1]) for s,l in c]); return np.real(np.fft.fft(phi))/N
if __name__=='__main__':
    for k in P:
        for n in (12,20,28):
            f=F(*P[k]); p=law(f,n); i=np.argsort(-p)[:4]; j=np.arange(-40,41); best=[]
            for sg in (1,-1):
                z=sg*(f.t-n*(f.g-f.b)); w=np.exp(-np.pi*(j+(z%1))**2/f.T); w/=w.sum()
                for ref in (1,-1):
                    for sh in range(11):
                        q=np.zeros(11); np.add.at(q,(ref*j+sh)%11,w); best.append((abs(q-p).max(),sg,ref,sh))
            print(k,n,"probs",dict(zip(i.tolist(),np.round(p[i],4))),"z %.3f"%((f.t-n*(f.g-f.b))%1),"best fits",[(round(a,4),b,c,d) for a,b,c,d in sorted(best)[:2]])
