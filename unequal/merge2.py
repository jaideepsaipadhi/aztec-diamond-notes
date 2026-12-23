"""Which claim is violated? (3) at random points; (2) near sides, distance d from the side, where the level that a tiny pole p_i can reach is computed analytically: compare the first merge level of p_i with lam."""
from merge import *
for tau,a in ((.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25))):
    S=Lev(tau,a); a=np.array(a); rng=np.random.default_rng(5); v3=0
    for q in range(110):
        while 1:
            x=rng.uniform(-1,1,2)*a[:2]; x=np.array([x[0],x[1],-x.sum()])
            if abs(x[2])<a[2]*.99 and np.linalg.norm(x)>.2: break
        lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False); cp=p2 if abs(p1-lam)<abs(p2-lam) else p1; cm=q2 if abs(q1-lam)<abs(q2-lam) else q1; isp=[po] if cp>lam+.06 else [0,1,2]; isq=[qo] if cm<lam-.06 else [0,1,2]; v3+=not any(i!=k for i in isp for k in isq)
    print("RES tau",tau,"claim (3): violations",v3,"of 110")
    for i in range(3):
        j,k=[l for l in range(3) if l!=i]
        for u in (.1,.3,.5,.7,.9):
            o=[]
            for d in (.03,.01,.003,.0005):
                x=np.zeros(3); x[i]=-(1-d)*a[i]; lo=max(-a[j],-x[i]-a[k]); hi=min(a[j],-x[i]+a[k]); x[j]=lo+u*(hi-lo); x[k]=-x[i]-x[j]; lam,m,M=merge(S,x); mi=min(m[tuple(sorted((i,j)))],m[tuple(sorted((i,k)))]); p1,p2,po,_=split(m); cp=p2 if abs(p1-lam)<abs(p2-lam) else p1; o.append("%+.3f%s"%(mi-lam,'' if (po==i or cp<lam+.06) else '!'))
            if any('!' in q for q in o): print("RES   side",i,"u",u,"(merge level of p_i)-lam at d=.03,.01,.003,.0005:",o,flush=True)
