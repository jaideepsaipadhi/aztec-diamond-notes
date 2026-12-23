"""Straight interface x=r v, v = middle of the sector q_k at the centre (k=0: local terms of O_1, k=1: O_2).  For r: is x in the cell {lam>c+}, does it carry a local term with itself (X) or not (g); '?' = u-c+ below the grid resolution.
Then: bad pairs along the ray, and whether every bad pair satisfies (x-y).l(c0) < d(x,y) (weight lam - const) when u=lam; and the minimal cycle mean on the ray."""
import sys
from localtop import *
from allrows_gaps import gaps
exec(open('weight.py').read().split('CASES=')[0].split('import sys')[1])
c=int(sys.argv[1]); tau,a,V=[(.4,(1.5,1.5,1.),[(.82,-.39,-.43),(-.39,.82,-.43)]),(.65,(1.5,1.5,1.),[(.81,-.47,-.34),(-.47,.81,-.34)]),(.4,(2.,1.75,1.25),[(.82,-.41,-.41),(-.35,.81,-.46)]),(.5,(1.375,1.375,1.),[(.81,-.34,-.47),(-.34,.81,-.47)])][c]
S=Lev(tau,a); graph(S); a_=np.array(a); L=S.l[:,-1,:]; ny=S.ny; l0=S.l[:,S.jc,0]
for v in V:
    v=np.array(v); v-=v.mean(); rm=(a_/abs(v)).min(); s='';R=[]
    for r in np.linspace(.2*rm,.98*rm,28):
        x=r*v; lam,m,M=merge(S,x); p1,p2,po,_=split(m); q1,q2,qo,_=split(M,False)
        if not abs(p2-lam)<abs(p1-lam) and p2-p1>.04: s+='.'; continue
        F=S.F(x); mu=[F[j][-1].max() for j in (0,1)]; u=min([lam]+[t for t in mu if t>p1+.015]); cm=q2 if abs(q1-lam)<abs(q2-lam) else q1
        if u-p1<.02: s+='?'; continue
        Pc=comp(S,F,(u+p1)/2+.003,S.mark['p',[l for l in range(3) if l!=po][0]])[:,ny]; Q=comp(S,-F,-(cm+.005),S.mark['q',qo])[:,ny]; g=[gaps(Pc[j]) or [] for j in (0,1)]; R.append((x,u,cm,g,Q,lam)); s+='X' if any(Q[j][z].all() for j in (0,1) for z in g[j]) else 'g'
    N=len(R); X=np.array([r[0] for r in R]); u=np.array([r[1] for r in R]); cm=np.array([r[2] for r in R]); B=np.array([[any(q[4][j][z].all() for j in (0,1) for z in p[3][j]) for q in R] for p in R]); np.fill_diagonal(B,False)
    D=X[:,None]-X[None]; d=(D@L).max(-1); W=u[:,None]-cm[None]
    print("RES tau",tau,"a",a,"v",np.round(v,2),"r from",round(.2*rm,2),"to",round(.98*rm,2),":",s,"| bad pairs",int(B.sum()),"of",N*(N-1),", of these violating lam-weight:",int((B&(D@l0>=d)).sum()),"| gap %.3f, min cycle mean %.4f"%(np.diag(W).min(),mcm(np.where(B,np.minimum(W,d),W))),flush=True)
