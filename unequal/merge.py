"""Merge levels on the whole hexagon. m_ab = lowest level joining p_a,p_b in {F_x<level}; dual M_ab for q. lam=F_x(c0).
Claims (Theorem D'): (1) the two distinct merge levels of the p are {lam, c+}, of the q {lam, c-}, with c- <= c+ (liquid: equal). (2) near the side x_i=-a_i: p_i merges at c+ (chart i allowed).
(3) if chart i is allowed for b and k for w at the same point, a choice i!=k exists; in the case c-<lam<c+: isolated p_i, isolated q_n, n!=i."""
import collections
from levels2 import *
def merge(S,x):
    F=S.F(x); lam=np.mean([F[0][S.jc,0],F[1][S.jc,0]]); m={}; M={}
    for a_,b_ in ((0,1),(0,2),(1,2)): m[a_,b_]=S.flood(F,[S.mark['p',a_]],{S.mark['p',b_]:'p'})[0]; M[a_,b_]=-S.flood(-F,[S.mark['q',a_]],{S.mark['q',b_]:'q'})[0]
    return lam,m,M
def split(m,low=True):   # returns (first merge level, second), odd one out
    k=min(m,key=m.get) if low else max(m,key=m.get); v=sorted(m.values()) if low else sorted(m.values())[::-1]; odd=({0,1,2}-set(k)).pop(); return v[0],v[2],odd,abs(v[1]-v[2])
if __name__=='__main__':
    rng=np.random.default_rng(2)
    for tau,a in ((.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.))):
        S=Lev(tau,a); a=np.array(a); st=collections.Counter(); w=[0,9.,0]; bad=0; case=collections.Counter()
        for q in range(150):
            while 1:
                x=rng.uniform(-1,1,2)*a[:2]; x=np.array([x[0],x[1],-x.sum()])
                if abs(x[2])<a[2]*.99 and np.linalg.norm(x)>.2: break
            side=None
            if q>=110:                       # points near a side x_i=-a_i
                side=q%3; j,k=[l for l in range(3) if l!=side]; x[side]=-.985*a[side]; u=rng.uniform(.1,.9); lo=max(-a[j],-x[side]-a[k]); hi=min(a[j],-x[side]+a[k]); x[j]=lo+u*(hi-lo); x[k]=-x[side]-x[j]
            lam,m,M=merge(S,x); p1,p2,po,e1=split(m); q1,q2,qo,e2=split(M,False); d1=min(abs(p1-lam),abs(p2-lam)); d2=min(abs(q1-lam),abs(q2-lam)); cp=p2 if abs(p1-lam)<abs(p2-lam) else p1; cm=q2 if abs(q1-lam)<abs(q2-lam) else q1
            w[0]=max(w[0],d1,d2); w[1]=min(w[1],cp-cm); kind='liquid' if abs(cp-cm)<.012 else 'gas/frozen'; st[kind]+=1; isp=[po] if cp>lam+.02 else [0,1,2]; isq=[qo] if cm<lam-.02 else [0,1,2]; case[(len(isp),len(isq))]+=1
            if not any(i!=k for i in isp for k in isq): bad+=1
            if side is not None and side not in isp: bad+=1
        print("RES tau",tau,"a",tuple(a),dict(st),"| max distance of lam from the merge levels %.3f"%w[0],"| min(c+ - c-) %.4f"%w[1],"| violations of (2),(3):",bad,"| (#isolated p,#isolated q):",dict(case),flush=True)
