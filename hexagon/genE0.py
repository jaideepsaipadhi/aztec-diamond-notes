# WARNING: wrong sign on one bounded-oval branch; use signfix.py (NOTES 12.39)
import numpy as np, sys, itertools
from scipy.integrate import quad
from tcurve import setup, real_roots
def analyse(wh,wv):
    W,Pc,lr,Pl,cz=setup(wh,wv)
    c1,c2,c3=[np.poly1d(np.trim_zeros(cz[i],'f') if np.any(cz[i]) else [0]) for i in (1,2,3)]
    disc=(18*c1*c2*c3-4*c1**3*c3+c1**2*c2**2-4*c2**3-27*c3**2)
    br=sorted([float(r.real) for r in np.roots(disc.coeffs) if abs(r.imag)<1e-7 and abs(r.real)<1e5])
    zer=sorted([float(r.real) for r in np.roots(c3.coeffs) if abs(r.imag)<1e-7 and abs(r.real)<1e5])
    # bounded oval: interval [zmin,zmax] among branch points where #real roots = 3 inside and positive z
    nr=lambda z: len(real_roots(lr,z))
    rr=lambda z: real_roots(lr,z)
    pos=[b for b in br if b>1e-4]; cand=[]
    for lo,hi in zip(pos[:-1],pos[1:]):
        if nr((lo+hi)/2)!=3: continue
        qa=rr(hi*(1-1e-6)); qb=rr(lo*(1+1e-6))
        pa=(0,1) if abs(qa[1]-qa[0])<abs(qa[2]-qa[1]) else (1,2); pb=(0,1) if abs(qb[1]-qb[0])<abs(qb[2]-qb[1]) else (1,2)
        if pa==pb: cand.append((lo,hi))
    assert len(cand)==1, cand
    zmin,zmax=cand[0]
    # identify which two roots merge at zmax (bounded oval branches) : compare just inside
    zi=zmax-1e-6*zmax; q=rr(zi); gaps=[abs(q[1]-q[0]),abs(q[2]-q[1])]
    pair=(0,1) if gaps[0]<gaps[1] else (1,2); other=({0,1,2}-set(pair)).pop()
    zj=zmin+1e-6*zmin; q2=rr(zj); gaps2=[abs(q2[1]-q2[0]),abs(q2[2]-q2[1])]; pair2=(0,1) if gaps2[0]<gaps2[1] else (1,2)
    assert pair==pair2, "bounded oval pairing differs at ends"
    f=lambda z,k: 1/Pl(z,rr(z)[k])
    per=quad(lambda z:f(z,pair[0]),zmin,zmax,limit=500)[0]-quad(lambda z:f(z,pair[1]),zmin,zmax,limit=500)[0]
    c=1/per   # normalise: bounded-oval period = 1 (orientation: lower branch forward)
    # adjugate zeros on bounded oval
    def adj(M): return np.array([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(M,j,0),i,1)) for j in range(3)] for i in range(3)])
    zs=np.linspace(zmin*(1+1e-6),zmax*(1-1e-6),4001); Qs={}
    for kind in ('c','r'):
        for k in range(3):
            best=None
            for z in zs:
                for b in pair:
                    l=rr(z)[b]; A=adj(l*np.eye(3)-W(z)); v=A[:,k] if kind=='c' else A[k,:]
                    s=np.linalg.norm(v)/max(1,abs(l))**2
                    if best is None or s<best[0]: best=(s,z,b)
            _,z,b=best
            D=c*quad(lambda s:f(s,b),z,zmax,limit=500)[0]*(1 if b==pair[0] else -1)
            Qs[kind+str(k)]=(z,rr(z)[b],D)
    # unbounded oval: from R1=(zmax, root 'other') follow increasing z to +inf, and the other pieces;
    # collect tentacle positions by tracing all arcs outside the bounded oval and gluing.
    return dict(zmin=zmin,zmax=zmax,br=br,zer=zer,pair=pair,other=other,c=c,Qs=Qs,rr=rr,f=f,Pl=Pl,lr=lr)
if __name__=='__main__':
    for Wn in sys.argv[1:]:
        wh,wv=np.load(Wn+'.npy'); d=analyse(wh,wv)
        print(Wn,"branch",np.round(d['br'],5),"lam=0 at",np.round(d['zer'],5),"pair",d['pair'])
        for k,v in d['Qs'].items(): print("  ",k,"z=%.5f lam=%.5f D=%.6f"%v)
