"""Map of the cell {lam>c+} round gas region 1 on a grid: '.' other cells (one chart only), 'g' interface point without, 'X' with a local term of order 1 next to itself (a gap of P' on O_1 inside Q_k), 's' outside. u=min(lam, max>c+)."""
import sys
from localtop import *
from allrows_gaps import gaps
c=int(sys.argv[1]); tau,a,xs=[(.4,(1.5,1.5,1.),(1.21,-1.21,0.)),(.65,(1.5,1.5,1.),(1.15,-1.15,0.)),(.4,(2.,1.75,1.25),(1.67,-1.4,-.27)),(.5,(1.375,1.375,1.),(1.01,-1.01,0.))][c]
S=Lev(tau,a); graph(S); a_=np.array(a); L=S.l[:,-1,:]; G=S.G[-1]; xs=np.array(xs); two=lambda f:((f>np.roll(f,1))&(f>=np.roll(f,-1))).sum()==2
s=1 if two(G+xs@L) else -1; rows=[]
for p in np.linspace(.1,.98,12):
    r=''
    for q in np.linspace(-.02,-.98,12):
        x=s*np.array([p*a[0],q*a[1],-p*a[0]-q*a[1]])
        if abs(x[2])>=a[2]*.98: r+='s '; continue
        lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False); gas=two(G+x@L)
        if not(abs(p2-lam)<abs(p1-lam) and p2-p1>.04): r+=', ' if gas else '. '; continue
        cm=q2 if abs(q1-lam)<abs(q2-lam) else q1; F=S.F(x); u=min([lam]+[F[j][-1].max() for j in (0,1) if F[j][-1].max()>p1+.02]); pair=[l for l in range(3) if l!=po]
        Pc=comp(S,F,(u+p1)/2+.005,S.mark['p',pair[0]])[:,S.ny]; Q=comp(S,-F,-(cm+.01),S.mark['q',qo])[:,S.ny]; b=any(Q[j][z].all() for j in (0,1) for z in (gaps(Pc[j]) or [])); r+=('X' if b else 'g')+('*' if gas else ' ')
    rows.append(r)
print("RES tau",tau,"a",a,"rows x1/a1 = .1 ... .98, columns -x2/a2 = .02 ... .98 (* = gas region of O_1; ',' gas, one chart)"); [print("RES   ",r) for r in rows]
