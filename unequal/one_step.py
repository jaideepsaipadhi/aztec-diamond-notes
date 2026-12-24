# One step of urban renewal A_m -> A_{m-1} for the weights with central Fock value tau (all from fock.py).
# CLAIM: the centre value stays tau if m is even (centre inactive) and becomes tau+1/2 if m is odd (centre active).
# Test: gauge invariants (alternating products round interior faces) after the step against those of the claimed weights; also other shifts as control.
# (first version allowed the inverse of the invariants too, which cannot separate tau from tau+1/2; orientation is now fixed)
import numpy as np, sys
sys.path.insert(0,'../crossing'); from fock import *
off=lambda n: 0. if n%2==0 else .25                 # centre value = t + off(n) mod 1
def edges(b,n,tau):
    f=F(b,(0.,.25,.5,.75),tau-off(n)); c=((n+1)//2,(n+2)//2-1,-(n//2),-((n+1)//2)); val=c[1]*.25+c[2]*.5+c[3]*.75
    assert abs((val-off(n)+.5)%1-.5)<1e-9
    M,W,B=K(f,n); M=M.tocsr(); return {((i+x)/2,(j+y)/2):abs(M[k,B[x,y]]) for (i,j),k in W.items() for x in (i-1,i+1) for y in (j-1,j+1) if (x,y) in B}
def inv(E,p,q):   # face centre (p,q), four edges at (p+-1/2,q+-1/2)
    try: return E[p+.5,q+.5]*E[p-.5,q-.5]/(E[p+.5,q-.5]*E[p-.5,q+.5])
    except KeyError: return None
def renew(E,n):   # active faces: p odd, q even; opposite edges are exchanged and divided by the cell weight
    N={}
    for p in range(1,2*n,2):
        for q in range(2,2*n+1,2):
            a,b,c,d=E[p+.5,q+.5],E[p-.5,q+.5],E[p-.5,q-.5],E[p+.5,q-.5]; D=a*c+b*d
            N[p+.5,q+.5]=c/D; N[p-.5,q-.5]=a/D; N[p-.5,q+.5]=d/D; N[p+.5,q-.5]=b/D
    return N
for b in (.3,.5):
    for m in (8,9,10,11):
        for tau in (.1,.37):
            E=renew(edges(b,m,tau),m); r=[]
            for add in (0.,.25,.5,.75):
                G=edges(b,m-1,tau+add); e=[]
                # A_{m-1} sits inside with the centre at the same place: shift by (1,1)
                for p in range(2,2*m-2):
                    for q in range(3,2*m-1):
                        if (p+q)%2:
                            u=inv(E,p,q); v=inv(G,p-1,q-1)
                            if u and v: e.append(abs(np.log(u/v)))
                r.append(max(e))
            print("b",b,"m",m,"tau",tau,"| mismatch for centre tau+0,1/4,1/2,3/4:",' '.join('%.1e'%x for x in r),"| claim: +%s"%("0" if m%2==0 else "1/2"),flush=True)
