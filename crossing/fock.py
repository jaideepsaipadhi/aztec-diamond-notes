"""Aztec diamond with Fock's genus-one weights. Vertices (i,j): white both even, i=0..2n, j=2..2n; black both odd, i=1..2n-1, j=1..2n+1; neighbours (i±1,j±1).
Strands: i-lines carry a (into black, i up) / g, j-lines carry B1 / B2; cyclic order a < B1 < g < B2 < a+1 on the outer oval."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
class F:
    def __init__(s,T,ang,t): s.q=np.exp(-np.pi*T); s.a,s.b,s.g,s.b2=ang; s.t=t; s.T=T; s.c=sum((-1)**k*2*s.q**((k+.5)**2)*(2*k+1)*np.pi for k in range(12))
    def E(s,x,y): return sum((-1)**k*2*s.q**((k+.5)**2)*np.sin((2*k+1)*np.pi*(y-x)) for k in range(12))/s.c
    def th(s,z): return 1+sum(2*s.q**(k*k)*np.cos(2*np.pi*k*z) for k in range(1,12))
    def psi(s,u): h=1e-6; return (np.log(abs(s.E(0,u+h)))-np.log(abs(s.E(0,u-h))))/(2*h)
    def ex(s,i,j,n):   # exponents (a,B1,g,B2) of d(p)+D, any parity
        return ((i+1)//2, (j+1)//2-(n+1), n-i//2, -(j//2))
    def d(s,i,j): e=s.ex(i,j,0); return e[0]*s.a+e[1]*s.b+e[2]*s.g+e[3]*s.b2   # reference n=0 : D = n g - n B1
def K(f,n,theta=0.,cut=None):
    W={}; B={}
    for i in range(0,2*n+1,2):
        for j in range(2,2*n+1,2): W[i,j]=len(W)
    for i in range(1,2*n,2):
        for j in range(1,2*n+2,2): B[i,j]=len(B)
    r,c,v=[],[],[]
    th=lambda i,j: f.th(f.t+f.d(i,j))
    for (i,j),k in W.items():
        for si,sj,x,y in ((1,1,f.a,f.b),(-1,1,f.b,f.g),(-1,-1,f.g,f.b2),(1,-1,f.b2,f.a)):
            q=(i+si,j+sj)
            if q in B:
                val=f.E(x,y)/(th(i+si,j)*th(i,j+sj))
                if cut and theta:     # defect line from centre face: vertical line i = i0+1/2, j < j0
                    lo,hi=min(i,i+si),max(i,i+si)
                    if lo==cut[0] and (j+j+sj)/2<cut[1]: val=val*np.exp(1j*theta*(1 if si>0 else -1))
                r.append(k); c.append(B[q]); v.append(val)
    return sp.csc_matrix((v,(r,c)),shape=(len(W),len(B))),W,B
