"""General lozenge regions: sets W (white) and B (black) of positions p. w_p joins b_p [1], b_{p+(1,0)} [wh], b_{p+(1,1)} [wv].
LGV: w without b = path start, b without w = path end. Exact window pmf via det(I + dW R M0^-1 L)."""
import numpy as np
from flint import arb, arb_mat, ctx
def hexa(N):
    P=lambda x:range(max(0,x-N),min(N-1+x,2*N-1)+1)
    return {(x,y) for x in range(2*N) for y in P(x)},{(x,y) for x in range(1,2*N+1) for y in P(x)}
def old(p,N,r):          # frame-r white position -> original frame
    for _ in range(r): X,Y=p; x=2*N-1-Y; p=(x,X-N+x)
    return p
def oldb(p,N,r):         # frame-r black b'_{p'} : 1-edge partner; r-th frame: b^{(r)}_p = b^{(r-1)}_{q+(1,0)}
    for _ in range(r): X,Y=p; x=2*N-1-Y; p=(x+1,X-N+x)
    return p
def right(R,N,k,r=0,d=0):   # top k ends of the right side of frame r raised by 1; side sits at X=2N+d
    W,B=set(R[0]),set(R[1]); w=lambda *p: old(p,N,r); b=lambda *p: oldb(p,N,r); S=2*N+d
    if k is not None: B.remove(b(S,2*N-k))
    B.add(b(S,2*N))
    for X in range(N+1,S): W.add(w(X,2*N)); B.add(b(X,2*N))
    return W,B
def left(R,N,k,r=0,d=0):    # bottom k starts of the left side lowered by 1; side at X=-d
    W,B=set(R[0]),set(R[1]); w=lambda *p: old(p,N,r); b=lambda *p: oldb(p,N,r)
    if k is not None: W.remove(w(-d,k-1))
    W.add(w(-d,-1))
    for X in range(-d+1,N): W.add(w(X,-1)); B.add(b(X,-1))
    return W,B
def shift(R,s=3): return tuple({(x+s,y+s) for x,y in A} for A in R)
def paths(R,wh,wv,x0,x1,one):
    """yield nothing; helper closure stepping a row dict from column x to x+1"""
def step(row,x,W,B,wh,wv):
    n={}
    for y,v in row.items():
        for dy,c in ((0,wh[x%3][y%3]),(1,wv[x%3][y%3])):
            q=(x+1,y+dy)
            if q in B: n[y+dy]=n[y+dy]+v*c if y+dy in n else v*c
    return n
def lgv(R,wh,wv,one):       # full LGV matrix (small checks)
    W,B=R; S=sorted(W-B); E=sorted(B-W); xm=max(x for x,y in B); M=[]
    for sx,sy in S:
        row={sy:one}; got={}
        for x in range(sx,xm):
            n=step(row,x,W,B,wh,wv); row={}
            for y,v in n.items():
                if (x+1,y) in W: row[y]=v
                else: got[(x+1,y)]=v
        M.append([got.get(e,0*one) for e in E])
    return M
def pmf(R,wh,wv,X0,Y0,K=243,prec=2400):
    ctx.prec=prec; W,B=R; S=sorted(W-B); E=sorted(B-W); assert len(S)==len(E)
    H=[[arb(float(wh[x][y])) for y in range(3)] for x in range(3)]; V=[[arb(float(wv[x][y])) for y in range(3)] for x in range(3)]
    xl,xr=X0-1,X0+8; xm=max(x for x,y in B); Y=max(y for x,y in W|B)+1; n=len(S); z=arb(0); ei={e:i for i,e in enumerate(E)}
    D=arb_mat(n,n); L=[[z]*Y for _ in range(n)]; Rm=[[z]*n for _ in range(Y)]
    def run(sx,sy,stop,i=None,out=None):
        row={sy:arb(1)}
        for x in range(sx,xm):
            if x==stop: return row
            m=step(row,x,W,B,H,V); row={}
            for y,v in m.items():
                if (x+1,y) in W: row[y]=v
                elif out is not None: out(ei[(x+1,y)],v)
        return row
    for i,(sx,sy) in enumerate(S):
        if sx<=xl:
            def o(j,v,i=i): D[i,j]=D[i,j]+v
            for y,v in run(sx,sy,xl,out=o).items(): L[i][y]=v
        else:
            assert sx>xr
            def o(j,v,i=i): D[i,j]=D[i,j]+v
            run(sx,sy,None,out=o)
    for (ex,ey) in E: assert ex<=xl or ex>xr
    # backward vectors to the ends beyond the window
    for j,(ex,ey) in enumerate(E):
        if ex<=xr: continue
        col={ey:arb(1)}
        for x in range(ex-1,xr-1,-1):
            m={}
            for y,v in col.items():
                for dy,C in ((0,H),(1,V)):
                    q=(x,y-dy)
                    if q in W: t=v*C[x%3][(y-dy)%3]; m[y-dy]=m[y-dy]+t if y-dy in m else t
            col={y:v for y,v in m.items() if (x,y) in B or x==xr and (x,y) in W} if x>xr else m
        for y,v in col.items(): Rm[y][j]=v
    st=np.zeros((9,Y,Y))
    for i,x in enumerate(range(xl,xr)):
        for y in range(Y):
            if (x,y) not in W: continue
            if (x+1,y) in B: st[i,y,y]=wh[x%3][y%3]
            if (x+1,y+1) in B: st[i,y,y+1]=wv[x%3][y%3]
        assert all((x+1,y) in W for (xx,y) in B if xx==x+1)
    Lm=arb_mat(L); Rm=arb_mat(Rm); W0=arb_mat(Y,Y,[arb(1) if i==j else z for i in range(Y) for j in range(Y)])
    for i in range(9): W0=W0*arb_mat([[arb(float(q)) for q in r] for r in st[i]])
    G=Rm*(D+Lm*W0*Rm).solve(Lm); assert max(float(G[i,j].rad()) for i in range(Y) for j in range(Y))<1e-20
    G=np.array([[float(G[i,j].mid()) for j in range(Y)] for i in range(Y)]); cf=np.array([sum(1 for j in range(9) if y<Y0+j) for y in range(Y)])
    W00=np.eye(Y)
    for i in range(9): W00=W00@st[i]
    phi=np.zeros(K,complex); cen=round(81*(-(X0+4)/3+2*(Y0+4)/3))
    for k in range(K//2+1):
        t=2*np.pi*k/K; Q=np.exp(1j*t*cf); Wt=np.eye(Y,dtype=complex)
        for i in range(9): Wt=(Wt@st[i])*Q[None,:]
        phi[k]=np.linalg.det(np.eye(Y)+(Wt-W00)@G)*np.exp(-1j*t*cen)
        if k: phi[K-k]=np.conj(phi[k])
    return np.real(np.fft.fft(phi))/K
