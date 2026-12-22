import numpy as np
from hexinv import *
# (1) telescoping (Fay): K(w,b) g_w(eta) g_b(zeta) = H_f - H_f' for the two faces f=w+e_i, f'=w+e_j of the edge (sign fixed), H_f = theta(t+d(f)+eta-zeta)/(theta(t+d(f)) E(zeta,eta)) * prod (E(al,eta)/E(al,zeta))^{f}
h=Hx(.4,.13); rng=np.random.default_rng(1); err=0; d=lambda n:float(np.dot(n,AL))
for _ in range(60):
    z,e=rng.random(2)+1j*rng.uniform(-.1,.1,2); w=rng.integers(-3,3,3); w[2]=-1-w[0]-w[1]; i,j=[(0,1),(1,2),(2,0)][rng.integers(3)]; b=w.copy(); b[i]+=1; b[j]+=1; f=w.copy(); f[i]+=1; g=w.copy(); g[j]+=1
    pw=lambda n,u: np.prod([h.E(AL[k],u)**float(n[k]) for k in range(3)]); K=h.E(AL[i],AL[j])/(h.th(h.t+d(f))*h.th(h.t+d(g)))
    H=lambda f: h.th(h.t+d(f)+e-z)/(h.th(h.t+d(f))*h.E(z,e))*pw(f,e)/pw(f,z); L=K*h.th(h.t+e+d(w))*pw(w,e)*h.th(-h.t+z-d(b))/pw(b,z); err=max(err,min(abs(L-H(f)+H(g)),abs(L+H(f)-H(g)))/abs(L))
print("telescoping identity, max rel. error %.1e"%err)
# (2) levels on the rays (-s,-s,2s) (and permutations by symmetry): zeta loops V_q >= M+s*l0, eta loops V_p < that - gap
for tau in (.1,.2,.3,.45,.6,1.,2.):
    h=Hx(tau,0.); v=1j*np.linspace(1e-4,tau/2,4001); Lc=lambda u: sum(s_[k]*(np.log(abs(h.Eh(AL[k],u)))-np.log(abs(h.Eh(AL[k]+1,u)))) for k in range(3)); lg=lambda k,u:np.log(abs(h.E(AL[k],u))); M=Lc(AL[0]+v)[-1]; ok=True; worst=9
    for s in np.linspace(0,.5,26):
        for ax in range(3):         # ray with n_ax = 2s
            c=np.full(3,-s); c[ax]=2*s; F_=lambda u:Lc(u)+sum(c[k]*lg(k,u) for k in range(3)); o=[k for k in range(3) if k!=ax]
            qpos={0:AL[0],1:AL[1]+1,2:AL[2]}; ppos={0:AL[0]+1,1:AL[1],2:AL[2]+1}
            # all pairs of zeta loops used on this ray (V_q for q-index in the two minimal families) against all eta loops used by columns on this ray (V_p, two minimal families)
            z=min(F_(qpos[k]+v).min() for k in o); e=max(F_(ppos[k]+v).max() for k in o); worst=min(worst,z-e); ok&=z-e>=2*M-1e-9 or s>0
    print("tau",tau,"gap 2M %.4f"%(2*M),"min over all rays, s in [0,1/2] of (zeta level - eta level): %.4f"%worst)
