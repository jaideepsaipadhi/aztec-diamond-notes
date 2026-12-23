"""Where is an oval O_j swallowed at the critical level?  nu_j=min F_x, mu_j=max F_x on O_j.  p swallows O_j if mu_j < c+ ; q swallows if nu_j > c-.
Also at the centre, and on the interfaces (cells lam>c+)."""
import sys,collections
from localtop import *
for tau,a in ((.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.))):
    S=Lev(tau,a); graph(S); a_=np.array(a); rng=np.random.default_rng(1); G=S.G[-1]; print("RES tau",tau,"a",a,"centre: F on O_1 in [%.3f,%.3f], on O_2 in [%.3f,%.3f] (critical level 0)"%(G.min(),G.max(),(-G).min(),(-G).max()))
    c=collections.Counter(); wi=9; pos=[]
    for q in range(int(sys.argv[1])):
        while 1:
            x=rng.uniform(-1,1,2)*a_[:2]; x=np.array([x[0],x[1],-x.sum()])
            if abs(x[2])<a[2]*.99 and np.linalg.norm(x)>.1: break
        lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False); cp=p2 if abs(p1-lam)<abs(p2-lam) else p1; cm=q2 if abs(q1-lam)<abs(q2-lam) else q1; F=S.F(x)[:,-1]; o=[]
        for j in (0,1): o.append('p' if F[j].max()<cp-.02 else 'q' if F[j].min()>cm+.02 else '-')
        kind='gas' if cp-cm>.012 and any(F[j].min()<cm+.03 and F[j].max()>cp-.03 for j in (0,1)) else 'x'; cell='iface' if lam>cp+.06 else 'other'; c[cell,''.join(sorted(o))]+=1
        if cell=='iface' and ''.join(sorted(o))=='--': pos.append(np.round(x,2))
    print("RES   (cell, ovals: -=not swallowed, p, q):",dict(c)); print("RES   interface points with no swallowed oval:",[tuple(float(v) for v in p) for p in pos[:8]],flush=True)
