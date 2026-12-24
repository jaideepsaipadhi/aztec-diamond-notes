# Lemma "tiltdecay": edge probabilities in a window under e^{l S_F} are those of a full plane model + O(e^{-cn}).
# REGISTERED (before running): fixed box F of half side 4 at the centre, fixed l; edge probabilities p_n in the box at sizes n, n+4.
#  Requirement: max|p_n-p_{n+4}| falls by a factor >= 5 from n=12 to n=28 for each (b,l), l in {0,2,6}, b in {.3,.5}; at l=6 the last value may
#  exceed the one for l=0 by at most a factor 100.
import numpy as np, sys, scipy.sparse as sp, scipy.sparse.linalg as sl
sys.path.insert(0,'../crossing'); from fock import *
def probs(b,l,n,R=4,t=.1):
    f=F(b,(0.,.25,.5,.75),t); M,W,B=K(f,n); M=M.tocoo(); wl=list(W); bl=list(B)
    faces=[(p,q) for p in range(n-R,n+R+1) for q in range(n-R,n+R+1) if (p+q)%2]; cnt={}
    for p,q in faces: cnt.setdefault(p,[]).append(q)
    v=M.data.astype(float).copy()
    for m,(r,c) in enumerate(zip(M.row,M.col)):
        (i,j),(x,y)=wl[r],bl[c]; lo=min(i,x)
        if lo in cnt: v[m]*=np.exp(-l*(x-i)*sum((j+y)/2<q for q in cnt[lo])/len(faces))
    A=sp.csc_matrix((v,(M.row,M.col)),shape=M.shape); lu=sl.splu(A); out={}
    ws=[w for w in wl if max(abs(w[0]-n),abs(w[1]-n))<=R]; rhs=np.zeros((len(wl),len(ws)))
    for k,w in enumerate(ws): rhs[W[w],k]=1
    X=lu.solve(rhs); D=A.tocsr()
    for k,w in enumerate(ws):
        for sx in (1,-1):
            for sy in (1,-1):
                u=(w[0]+sx,w[1]+sy)
                if u in B: out[w[0]-n,w[1]-n,sx,sy]=X[B[u],k]*D[W[w],B[u]]
    return out
if __name__=='__main__':
    for b in (.3,.5):
        for l in (0.,2.,6.):
            P={n:probs(b,l,n) for n in range(12,37,4)}; d=[max(abs(P[n][e]-P[n+4][e]) for e in P[n]) for n in range(12,33,4)]
            print("b",b,"l",l,"max|p_n-p_{n+4}|, n=12..32:",' '.join('%.2e'%x for x in d),"| factor 12->28 %.1f"%(d[0]/d[4]),"| probs in [%.1e, 1-%.1e]"%(min(P[32].values()),1-max(P[32].values())),"| effect of tilt %.2e"%(max(abs(P[32][e]-P0[e]) for e in P0) if l else 0),flush=True)
            if l==0: P0=P[32]
