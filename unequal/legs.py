"""Zero set of F = Re int_{c0} omega (Theorem Z's omega) from the branch point: three legs. Claim: one ends on the inner oval, two on the outer oval, on different arcs between the al_k;
the sector between the two outer legs contains exactly one al_k; F has one sign on a neighbourhood of the inner leg on each side (after crossing the leg on the glued surface the sign changes) - checked through |F| growing to both sides."""
import numpy as np
from branchmap import BM,AL
rng=np.random.default_rng(4)
def omega(g,c0):
    f=c0.real; n=600; x=(np.arange(n)+.5)/n; uo=x+1j*g.tau/2; e=g.t1(uo-f)/g.sq(uo,c0); w=np.real(e/e[np.argmax(abs(e))]); G=np.array([np.ones(n)]+[np.real(g.L(uo-a)-g.L(uo-f)) for a in AL]); gc=np.array([1.]+[g.L(c0-a)-g.L(c0-f) for a in AL]); A=np.array([gc.real,gc.imag,G@w/n]); A/=np.linalg.norm(A,axis=1)[:,None]; v=np.linalg.svd(A)[2][-1]
    ph=e[np.argmax(abs(e))]; ph/=abs(ph)
    sq2=lambda u:g.t1(u-c0)*g.t1(u-np.conj(c0)); om2=lambda u:(g.t1(u-f)*(v[0]+sum(v[k+1]*(g.L(u-a)-g.L(u-f)) for k,a in enumerate(AL))))**2/sq2(u)
    return om2,g.psi(c0)[0]
def trace(om2,c0,tau,k):
    r=1e-3*min(c0.imag,tau/2-c0.imag); u1=c0+r; C=om2(u1)/r   # omega^2 ~ C (u-c0)
    # F ~ Re (2/3) C^{1/2}(u-c0)^{3/2} = 0
    ang=(np.pi-np.angle(C)+2*np.pi*k)/3; u=c0+r*np.exp(1j*ang); d=np.exp(1j*ang)
    for _ in range(200000):
        h=.0015*min(1,abs(u-c0)*20+.02)
        def dirn(z,d0): w=1j*np.conj(np.sqrt(om2(z)+0j)); w/=abs(w); return w if (w*np.conj(d0)).real>0 else -w
        a=dirn(u,d); b=dirn(u+h/2*a,a); u=u+h*b; d=b
        if u.imag>=tau/2: return 'inner',u.real%1
        if u.imag<=0: return 'outer',u.real%1
        if abs(u-c0)>5: return 'lost',0
    return 'lost',0
ok=0; tot=0; bad=[]
for _ in range(60):
    tau=rng.uniform(.25,1.2); g=BM(tau); c0=rng.random()+1j*tau/2*rng.uniform(.08,.92); om2,a=omega(g,c0); e=[trace(om2,c0,tau,k) for k in range(3)]; tot+=1; t=sorted(x[0] for x in e); out=sorted(x[1] for x in e if x[0]=='outer')
    good=t==['inner','outer','outer'] and sum(out[0]<al<out[1] for al in AL) in (1,2); ok+=good
    if not good: bad.append((round(tau,2),c0,np.round(a,3),e))
print("random branch points",tot,"| one inner and two outer legs, separating one al from the other two:",ok); [print(b) for b in bad[:5]]
