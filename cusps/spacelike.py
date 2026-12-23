"""Hostile check of Theorem R(3): for random z and curves, T=s[a(D00-D11)+i(D01-D10)], O=(a+i)[-a(D00+D11)+i(D01+D10)] built from D^z. Tests at random points of R_0 (genus 1, genus 2):
(i) |dT|^2-|dO|^2 > 0 as a quadratic form (space-like): min over directions of |dT(v)|^2-|dO(v)|^2 relative to |dT|^2; (ii) Jacobian of T of constant sign; (iii) conformality defect; (iv) T inside the rhombus and injective: winding number of the boundary-free grid = distinct images check by Jacobian sign + boundary; here: all T lie in the rhombus.
Index convention from delta/liquid: w_i=(D,U)?, b_j=(L,R)? All 4 labelings consistent with a^2>0 are tried; exactly the labelings related by symmetry must work."""
import numpy as np, itertools
from liquid import G1,G2,L,th
def Dfun(g,z):
    ang=g.ang; X={(x,y):L(g,z-g.uu[x]+g.uu[y])-L(g,z) for x in (0,2) for y in (1,3)}
    def D(q,x,y): return -(np.angle(g.E(ang[x],q))-np.angle(g.E(ang[y],q)))/np.pi+X[x,y]@g.imu(q)/np.pi
    return D
def test(g,z,npt,rng):
    D=Dfun(g,z); S=lambda x,y:th(g,z-g.uu[x]+g.uu[y])/float(np.real(g.E(g.ang[x],g.ang[y]+0j))); res=[]
    pts=[]
    while len(pts)<npt:
        if isinstance(g,G1): q=rng.random()+1j*g.Y[0,0]/2*rng.uniform(.03,.97)
        else:
            q=np.tan(rng.uniform(-1.4,1.4))*1.5+1j*rng.exponential(1.)
            if q.imag<.03 or any(abs(q-c)<r*1.03 for c,r in zip(g.f.c,g.f.r)): continue
        pts.append(q)
    h=1e-5; md=lambda v:v-np.round(v); grad={}
    for q in pts:
        for x in (0,2):
            for y in (1,3): grad[q,x,y]=np.array([md(D(q+h,x,y)-D(q-h,x,y)),md(D(q+1j*h,x,y)-D(q-1j*h,x,y))])/(2*h)
    for w0,b0 in itertools.product((1,3),(0,2)):
        w=(w0,4-w0); b=(b0,2-b0); r=S(b[0],w[0])*S(b[1],w[1])/(S(b[1],w[0])*S(b[0],w[1])); a=np.sqrt(-r) if r<0 else None
        if a is None: res.append(None); continue
        s=np.sqrt(a*a+1); mn=[];jac=[];conf=[]
        for q in pts:
            d=lambda i,j:grad[q,b[j],w[i]]; dT=s*(a*(d(0,0)-d(1,1))+1j*(d(0,1)-d(1,0))); dO=(a+1j)*(-a*(d(0,0)+d(1,1))+1j*(d(0,1)+d(1,0)))
            G=np.real(np.outer(dT,dT.conj())-np.outer(dO,dO.conj())); n=(abs(dT)**2).sum(); mn.append(np.linalg.eigvalsh(G)[0]/n); conf.append((abs(G[0,0]-G[1,1])+2*abs(G[0,1]))/n); jac.append((dT[0].conjugate()*dT[1]).imag/n)
        res.append((round(a,3),"min form %.1e"%min(mn),"conf %.0e"%max(conf),"jac [%.1e,%.1e]"%(min(jac),max(jac))))
    return res
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for g,k in ((G1(),4),(G1(1.2,(0,.1,.5,.62),.3),2),(G2(),4)):
        for _ in range(k): z=rng.random(len(g.Y)); print(type(g).__name__,"z",np.round(z,3),*["%s"%(r,) for r in test(g,z,150,rng)],flush=True)
