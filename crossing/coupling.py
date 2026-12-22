"""Swap coupling. (1) exact enumeration at n=3: law of (h' - h) from the coupling, q(f) = |E h'(f) - E h(f)| = P(path b->w goes round f), TV <= q.
(2) q(f0), centre face, from the rank-one formula, against rate r."""
import numpy as np,itertools,sys,json,scipy.sparse.linalg as sl
from fock import *
from aztec import P,C
def matchings(M,rows,cols):
    out=[]
    def rec(rs,used,wt,m):
        if not rs: out.append((wt,tuple(m))); return
        best=min(rs,key=lambda r:sum(M[r,c]!=0 and c not in used for c in cols))
        for c in cols:
            if c not in used and M[best,c]!=0: rec([r for r in rs if r!=best],used|{c},wt*abs(M[best,c]),m+[(best,c)])
    rec(list(rows),frozenset(),1.,[]); return out
def cutsign(W,B,cut):      # signed edges crossing the vertical defect line below the centre
    S={}
    for (i,j),k in W.items():
        for si in (1,-1):
            for sj in (1,-1):
                q=(i+si,j+sj)
                if q in B and min(i,i+si)==cut[0] and (2*j+sj)/2<cut[1]: S[k,B[q]]=si
    return S
def exact():
    n=3; f=F(*P['gen']); M,W,B=K(f,n); M=M.toarray(); S=cutsign(W,B,(2,3.5)); ht=lambda m: sum(S.get(e,0) for e in m)
    for b,w in (((1,7),(0,6)),((1,7),(0,2)),((5,7),(0,2)),((3,7),(0,4))):
        A=matchings(M,range(len(W)),range(len(B))); A1=matchings(M,[r for r in range(len(W)) if r!=W[w]],[c for c in range(len(B)) if c!=B[b]])
        Z,Z1=sum(x[0] for x in A),sum(x[0] for x in A1); L,L1={},{}
        for wt,m in A: L[ht(m)]=L.get(ht(m),0)+wt/Z
        for wt,m in A1: L1[ht(m)]=L1.get(ht(m),0)+wt/Z1
        E=sum(k*v for k,v in L.items()); E1=sum(k*v for k,v in L1.items()); tv=.5*sum(abs(L.get(k,0)-L1.get(k,0)) for k in set(L)|set(L1))
        # path side from superposition
        q=0; bad=0
        for wt,m in A:
            mm=dict((c,r) for r,c in m)
            for wt1,m1 in A1:
                r1=dict(m1); c=B[b]; s=0
                while True:
                    r=mm[c]; s+=S.get((r,c),0)
                    if r==W[w]: break
                    c=r1[r]; s-=S.get((r,c),0)
                bad+= s not in (0,-1,1); q-=s*wt*wt1/(Z*Z1)
        print("n=3 dents",b,w,"#tilings",len(A),len(A1),"E'-E %.12f  path %.12f  TV %.6f  Z'/Z-|Kinv| %.1e"%(E1-E,q,tv,Z1/Z-abs(np.linalg.inv(M)[B[b],W[w]])),"bad",bad)
def q(k,ns):
    f=F(*P[k]); Q=json.load(open('prereg_aztec.json'))[k]; R=[]
    for n in ns:
        M,W,B=K(f,n); S=cutsign(W,B,(n,n+.5)); lu=sl.splu(M); lt=sl.splu(M.T.tocsc()); o=[]
        for p,r in C:
            b=B[round(2*n*p)-1,2*n+1]; w=W[0,round(2*n*(1-r))]; e=np.zeros(len(W)); e[w]=1; kw=lu.solve(e); e=np.zeros(len(B)); e[b]=1; kb=lt.solve(e)
            o.append(abs(sum(s*M[y,x]*kw[x]*kb[y] for (y,x),s in S.items())/kw[b]))
        R.append(o)
    R=np.array(R)
    for m,c in enumerate(C): print(k,c,"rate pred",Q['%g %g'%c]['rate'],"q(centre)",' '.join('%.2e'%x for x in R[:,m]),"slopes",' '.join('%.4f'%((np.log(R[i,m]/R[i+1,m])-.5*np.log(ns[i+1]/ns[i]))/(ns[i+1]-ns[i])) for i in range(len(ns)-1)))
if __name__=='__main__':
    exact()
    for k in P: q(k,(8,16,24,32))
