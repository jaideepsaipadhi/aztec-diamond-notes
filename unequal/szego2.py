"""Approximate inverse on the genus 2 cover, tested against the exact inverse Kasteleyn matrix.
P(b,w) = oint_{p_i} oint_{q_k} [beta_b(zeta)/R^N(zeta)] [omega_w(eta) R^N(eta)] kappa(zeta,eta) (+ single integral as in hp_hex.approx),
kappa = th(z+D)/th(z) * h(zeta)h(eta)/th_odd(D),  D = a(eta)-a(zeta), a=(a_1,a_2) with oval periods delta_ij, h^2 = grad th_odd(0).da/du  (Szego kernel times sqrt(du) sqrt(du)).
All functions are continued along the outer oval (u mod 2)."""
import sys,numpy as np
from genus2 import G2,AL
from hexinv import Hx
from hexdd import Hex
P6=(7/6,1/2,11/6); Q6=(1/6,3/2,5/6)
class Sz:
    def __init__(s,tau,a,t):
        s.tau=tau; s.t=t; s.a=np.array(a,float); s.g=g=G2(tau); s.P=g.solve(a)[0][1]; s.c0=s.P[0]; s.C=s.a[2]/g.res(s.P)[2]; s.h1=Hx(tau,t); q=g.Q(s.P)[0][4]; S=2*np.pi/tau; s.Q=np.array([[S+q,S-q],[S-q,S+q]])/2
        s.f=s.c0.real; r=s.f+.21; v=np.linspace(0,tau/2,4001); z=g.h(r+1j*v,s.P); s.sg=np.sign(z[0].real); s.H=s.C*s.sg*np.imag(1j*(v[1]-v[0])/3*(z[0]+z[-1]+4*z[1:-1:2].sum()+2*z[2:-1:2].sum()))/np.pi
        # oval period of eta, continued up the line r from the real axis (positive root there)
        pv=r+1j*v; sq=g.sq(pv,s.c0); x=np.linspace(0,1,4001)+r+1j*tau/2; e=g.t1(x-s.f)/g.sq(x,s.c0); e*= (g.t1(pv[-1]-s.f)/sq[-1])/e[0]; s.X=np.real(np.trapezoid(e,x.real)); s.r=r
        # tables along Im u = y0, Re u in [-2.5,4.5]
        s.y0=.04; s.x=np.linspace(-2.65,4.5,28601); p=s.x+1j*s.y0; s.dx=s.x[1]-s.x[0]; s.eta=lambda u:g.t1(u-s.f)/s.root(u); s.om=lambda u:s.C*s.root(u)*np.real(1)*g.t4(u-s.P[1]-s.P[2])*g.t4(u-s.P[1]+s.P[2])/np.prod([g.t1(u-b) for b in AL],axis=0)
        om0=s.om; o1=np.real(om0(np.array([1/6+1e-3+0j]))[0]); sig=-1. if o1>0 else 1.; s.om=lambda u:sig*om0(u); s.resq=[float(np.real(s.om(np.array([c+1e-4+0j]))[0])*1e-4) for c in Q6+P6]
        cs=lambda f:np.concatenate([[0],np.cumsum((f(p[1:])+f(p[:-1])+4*f((p[1:]+p[:-1])/2))/6)])*s.dx
        y_=s.y0*(np.polynomial.legendre.leggauss(30)[0]+1)/2; w_=np.polynomial.legendre.leggauss(30)[1]*s.y0/2; up=lambda f:1j*(w_*f(s.x[0]+1j*y_)).sum()
        s.Ie=cs(s.eta)+up(s.eta); s.Io=cs(s.om)+up(s.om);      # start on the real axis, so that conjugation is exact
        K=np.arange(-4,5); s.k=np.array([(i,j) for i in K for j in K],float)
        d=np.array([.5,0.]); m=s.k+d; w=np.exp(-.5*np.einsum('ni,ij,nj->n',m,s.Q,m))*(-1.)**s.k[:,0]; gr=-(w[:,None]*(m@s.Q)).sum(0); s.gr=gr
        s.h2=lambda u:gr[0]*(1+s.eta(u)/s.X)/2+gr[1]*(1-s.eta(u)/s.X)/2; s.hp=np.unwrap(np.angle(s.h2(p)))
    def root(s,u):  # sqrt(th1(u-c0)th1(u-c0bar)), positive on the real axis (|Im u|<Im c0)
        w=lambda u:s.g.t1(u-s.c0)*s.g.t1(u-np.conj(s.c0)); return np.sqrt(w(u))
    def loc(s,u,f,I):     # integral from the table point below u to u by Gauss
        i=np.clip(np.round((u.real-s.x[0])/s.dx).astype(int),0,len(s.x)-1); a=s.x[i]+1j*s.y0; gx,gw=np.polynomial.legendre.leggauss(24); o=I[i].astype(complex)
        for x,wt in zip(gx,gw): o+=wt/2*(u-a)*f(a+(u-a)*(x+1)/2)
        return o,i
    def data(s,c,rad,M):  # circle round c (center on the axis)
        ph=rad*np.exp(1j*np.pi*(2*np.arange(M)+1)/M); u=c+ph; ab=np.stack([(u+s.loc(u,s.eta,s.Ie)[0]/s.X)/2,(u-s.loc(u,s.eta,s.Ie)[0]/s.X)/2])
        # omega has a pole at the centre: integrate from the point c+i rad along the circle
        top,_=s.loc(np.array([c+1j*rad]),s.om,s.Io); res=min((abs((c-x+.5)%1-.5),r) for x,r in zip(AL,s.a))[1]; sgn=np.sign(np.real(s.om(np.array([c+1e-3+0j]))[0])); res*=sgn; tp=c+1j*rad; gx,gw=np.polynomial.legendre.leggauss(40); Iom=top[0]+res*np.log((u-c)/(1j*rad))
        for x,wt in zip(gx,gw): q=tp+(u-tp)*(x+1)/2; Iom=Iom+wt/2*(u-tp)*(s.om(q)-res/(q-c))
        # h: continue the root from the table line to the circle
        i=np.clip(np.round((u.real-s.x[0])/s.dx).astype(int),0,len(s.x)-1); a=s.x[i]+1j*s.y0; st=np.linspace(0,1,41); v=s.h2(a[None]+(u-a)[None]*st[:,None]); pz=np.unwrap(np.angle(v),axis=0); pz+=s.hp[i]-pz[0]; h=np.sqrt(abs(v[-1]))*np.exp(.5j*pz[-1])
        return u,ph/M,ab,Iom,h
    def th(s,v,odd=False):
        d=np.array([.5,0.]) if odd else np.zeros(2); m=s.k[:,:,None]+d[None,:,None]+v.reshape(2,-1)[None]; e=np.exp(-.5*np.einsum('nia,ij,nja->na',m,s.Q,m));
        if odd: e=e*((-1.)**s.k[:,0])[:,None]
        return e.sum(0).reshape(v.shape[1:])
    def approx(s,N,bs,ws,z,rad=.12,M=64):
        h1=s.h1; d=lambda n:float(np.dot(n,AL)); o=np.zeros((len(bs),len(ws)),complex); cache={}; kc={}
        G=lambda c:cache.setdefault(c,s.data(c,rad,M)); z=np.array(z)-np.round(z)
        E=lambda u:np.array([h1.E(b,u) for b in AL])
        for y,w in enumerate(ws):
            j=int(np.argmax(np.array(w)+np.array([-1e-3,0,1e-3]))); Q=Q6[j]; ue,de,ae,Ie,he=G(Q); fw=h1.th(h1.t+ue+d(w))*np.prod(E(ue)**np.array(w,float)[:,None],axis=0)*de
            for xx,b in enumerate(bs):
                i=int(np.argmin(np.array(b)+np.array([1e-3,0,-1e-3]))); c=Q+1 if i==j else P6[i]
                while c>Q+1+1e-9: c-=2
                while c<Q-1-1e-9: c+=2
                sg=-1 if i==j else (1 if c>Q else -1); uz,dz,az,Iz,hz=G(c); fb=h1.th(-h1.t+uz-d(b))/np.prod(E(uz)**np.array(b,float)[:,None],axis=0)*dz
                kap=kc.get((c,Q)); kap=kc.setdefault((c,Q),(lambda D:s.th(D+z[:,None,None])/s.th(z.reshape(2,1))[0]*hz[:,None]*he[None,:]/s.th(D,True))(ae[:,None,:]-az[:,:,None])) if kap is None else kap; val=(fb[:,None]*kap*fw[None,:]*np.exp(N*(Ie[None,:]-Iz[:,None]))).sum()
                if i!=j and w[i]<b[i] and w[j]<b[j]: val+=(h1.th(h1.t+uz+d(w))*np.prod(E(uz)**np.array(w,float)[:,None],axis=0)*fb).sum()
                o[xx,y]=sg*val
        return o
if __name__=='__main__':
    tau=.4; a=(1.5,1.5,1.); t=.1; S=Sz(tau,a,t); u=np.array([.3+.05j,1.1-.03j]); D=np.array([[.001],[.0]]); print("RES residues at q, p:",np.round(S.resq,3)); print("RES c0",S.c0,"H",S.H,"X",S.X,"antiperiodic root check",abs(S.root(u+1)/S.root(u)))
    # diagonal residue of kappa
    ua,_,aa,_,ha=S.data(.3,.02,8); i0,i1=0,1; DD=(aa[:,i1]-aa[:,i0]).reshape(2,1); print("RES residue at the diagonal",(ha[i0]*ha[i1]/S.th(DD,True)[0]*(ua[i1]-ua[i0])))
    from g2pred import full
    xs=np.array(full(tau,a)['x'])
    for N in (8,12,16):
        A=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A); f=np.round(N*xs).astype(int); f[2]=-f[0]-f[1]; pts={'gas+':f,'gas-':-f,'liquid':np.array([-N//2,-N//2+1,2*(N//2)-1]),'half':np.array([(f[0])//2,-(f[0]//2),0])}
        names=list(pts); W=[tuple(int(v) for v in pts[n]+np.array([0,-1,0])) for n in names]; B=[tuple(int(v) for v in pts[n]+np.array([1,0,0])) for n in names]; ex=X.solve(W,[(b,k) for b in B for k in range(len(W))]).reshape(len(B),len(W)); best=None
        for sh in ((0,0),(.5,0),(0,.5),(.5,.5)):
            for sgn in (1,-1):
                z=np.array([-t+sgn*N*S.H+sh[0],-t-sgn*N*S.H+sh[1]]); p=S.approx(N,B,W,z); e=abs(p-ex)/abs(ex)
                if best is None or np.median(e)<np.median(best[0]): best=(e,sh,sgn,p)
        print("RES N",N,"best shift",best[1],"sign",best[2],"relative errors (rows b, columns w):")
        for n,row in zip(names,best[0]): print("RES    ",n," ".join("%.1e"%v for v in row),flush=True)
