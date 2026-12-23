"""(J0) over all branch points: Delta(u)=F_{x(u)}(u)-lambda(x(u)) on S_+ in the u-plane. Every component of {Delta<0} that ends at c0 must reach the outer oval (outer arctic curve), i.e. must not end only at O_1, O_2 (gas regions). Sheet 2: Delta -> -Delta.
Also reported: components of {Delta<0} not ending at c0, and those touching only gas regions."""
import numpy as np,sys,collections
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components as cc
from branchmap import BM,AL
def comps(s,c0,nx=240,ny=60,sub=8):
    f=c0.real; tau=s.tau; X=f+(np.arange(nx)+.5)/nx; im=tau/2*(np.arange(ny)+.5)/ny; h=tau/2/ny
    n=600; uo=f+(np.arange(n)+.5)/n+1j*tau/2; e=s.t1(uo-f)/s.sq(uo,c0); wo=np.real(e/e[np.argmax(abs(e))]); GG=np.array([np.ones(n)]+[np.real(s.L(uo-a)-s.L(uo-f)) for a in AL]); gc=np.array([1.]+[s.L(c0-a)-s.L(c0-f) for a in AL]); A=np.array([gc.real,gc.imag,GG@wo/n]); A/=np.linalg.norm(A,axis=1)[:,None]; v=np.linalg.svd(A)[2][-1]
    g=lambda u: v[0]+sum(v[k+1]*(s.L(u-a)-s.L(u-f)) for k,a in enumerate(AL))
    # root of th1(u-c0)th1(u-c0bar) with cut below c0: w^2; continuous on the slit strip: use sqrt(R/ref) tracked along rows from the oval
    U=X[None]+1j*im[:,None]; R=s.t1(U-c0)*s.t1(U-np.conj(c0)); ph=np.angle(R[::-1]); ph[0]=np.unwrap(ph[0]); ph=np.unwrap(ph,axis=0)[::-1]; q=np.sqrt(abs(R))*np.exp(.5j*ph); w=s.t1(U-f)/q*g(U)            # omega/du on the slit strip
    ref=w[-1][np.argmax(abs(w[-1]))]; # G: dG=Re(w du)
    dx=1/nx; F=np.zeros((ny,nx)); 
    # value at top row relative to c0 by fine integration along the line Re u=f+0.5/nx .. use line from c0 straight up shifted: path c0->oval at Re=f (above c0 no cut)
    t=(np.arange(300)+.5)/300; L=im[-1]-c0.imag
    if L<=0: return None
    P=np.concatenate([[X[0]+1j*im[-1]],(f+1j*(c0.imag+L*t**2))[::-1]]); 
    q2=s.t1(P-c0)*s.t1(P-np.conj(c0)); a2=np.unwrap(np.angle(q2)); a2+=ph[-1,0]-a2[0]; wp=s.t1(P-f)/(np.sqrt(abs(q2))*np.exp(.5j*a2))*g(P); I=(wp[1:][::-1]*(2*t*L*1j/300)).sum().real+(wp[0].real+wp[1].real)/2*(X[0]-f)
    top=I+np.concatenate([[0],np.cumsum((w[-1].real[1:]+w[-1].real[:-1])/2*dx)]); F[-1]=top
    for r in range(ny-2,-1,-1): F[r]=F[r+1]+ (w[r].imag+w[r+1].imag)/2*h      # Re(w * (-i h)) = Im w * h
    l0=np.log(abs(np.array([s.t1(c0-a) for a in AL]))); l=np.array([np.log(abs(s.t1(U-a))) for a in AL])-l0[:,None,None]; lp=np.array([s.L(U-a) for a in AL]); A_,B=lp[0]-lp[2],lp[1]-lp[2]; det=A_.real*B.imag-A_.imag*B.real; x1=(-w.real*B.imag+w.imag*B.real)/det; x2=(-A_.real*w.imag+A_.imag*w.real)/det
    D=F+x1*(l[0]-l[2])+x2*(l[1]-l[2]); M=np.stack([D<0,D>0]); jc=int(np.searchsorted(im,c0.imag)); idx=np.arange(2*ny*nx).reshape(2,ny,nx); E=[]
    for sh in (0,1):
        for a,b in ((np.s_[sh,1:,:],np.s_[sh,:-1,:]),(np.s_[sh,:,1:],np.s_[sh,:,:-1])): k=(M[a]&M[b]).ravel(); E.append(np.stack([idx[a].ravel(),idx[b].ravel()],1)[k])
        r=np.arange(ny); to=np.where(r<jc,1-sh,sh); k=M[sh,r,-1]&M[to,r,0]; E.append(np.stack([idx[sh,r,-1],idx[to,r,0]],1)[k])
    E=np.concatenate(E); _,lab=cc(sp.coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(idx.size,)*2),directed=False); lab=np.where(M,lab.reshape(M.shape),-1)
    z=((U-c0).real+.5)%1-.5+1j*(U-c0).imag; sz=min(c0.imag,tau/2-c0.imag); ring=(abs(z)<.45*sz)&(abs(z)>.2*sz); c=collections.Counter(int(v) for sh in (0,1) for v in lab[sh][ring] if v>=0); near=[v for v,m in c.items() if m>.08*ring.sum()]
    out=[bool((lab[:,0]==v).any()) for v in near]; allv,cnt=np.unique(lab[lab>=0],return_counts=True); other=[(int(m),bool((lab[:,0]==v).any()),bool((lab[:,-1]==v).any())) for v,m in zip(allv,cnt) if v not in near and m>12]
    return out,other,[bool((lab[:,-1]==v).any()) for v in near]
if __name__=='__main__':
    for tau in map(float,sys.argv[1:]):
        s=BM(tau); bad=[];C=collections.Counter();O=collections.Counter(); n=0
        for y in np.linspace(.12,.88,20):
            for xx in np.arange(18)/54+.004:
                r=comps(s,xx+.5j*y*tau)
                if r is None: continue
                n+=1; C[len(r[0]),sum(r[0])]+=1
                if not all(r[0]): bad.append((round(xx,3),round(y,3)))
                for m,o,i in r[1]: O['outer' if o and not i else 'both' if o else 'gas only' if i else 'interior']+=1
        print("RES tau",tau,"c0",n,"| (components of {lam>c} at c0, of which reach the outer arctic curve):",dict(C),"| failures of (J0):",len(bad),bad[:6],"| other components, by what they touch:",dict(O),flush=True)
