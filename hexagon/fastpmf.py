"""Exact window pmf via M(t)=L W(t) R: det M(t)/det M(0) = det(I + (W(t)-W(0)) G), G = R M(0)^-1 L computed once in arb."""
import numpy as np, sys, time
from flint import arb, arb_mat, ctx
def pmf(wh,wv,a,b,c,X0,Y0,K=243,prec=None,robust=0,ends=None,starts=None):
    ctx.prec=prec or max(1500,30*(a+b+c)); W=b+c; ends=ends or [c+j for j in range(a)]; starts=starts or list(range(a)); Y=max(ends)+1          # y in 0..a+c-1
    H=[[arb(float(wh[x][y])) for y in range(3)] for x in range(3)]; V=[[arb(float(wv[x][y])) for y in range(3)] for x in range(3)]
    def fwd(rows,x0,x1):                                            # row vectors, columns x0->x1
        for x in range(x0+1,x1+1):
            h,v=H[(x-1)%3],V[(x-1)%3]; new=[]
            for r in rows:
                n=[None]*Y
                for y in range(Y):
                    s=None
                    if r[y] is not None: s=r[y]*h[y%3]
                    if y and r[y-1] is not None:
                        t=r[y-1]*v[(y-1)%3]; s=t if s is None else s+t
                    n[y]=s
                new.append(n)
            rows=new
        return rows
    xL,xR=X0-1,X0+8
    L=fwd([[arb(1) if y==starts[i] else None for y in range(Y)] for i in range(a)],0,xL)
    # backward: cols[j][y] = weight from (xR,y) to end (W,c+j)
    cols=[[arb(1) if y==ends[j] else None for y in range(Y)] for j in range(a)]
    for x in range(W,xR,-1):
        h,v=H[(x-1)%3],V[(x-1)%3]; new=[]
        for r in cols:
            n=[None]*Y
            for y in range(Y):
                s=None
                if r[y] is not None: s=r[y]*h[y%3]
                if y+1<Y and r[y+1] is not None:
                    t=r[y+1]*v[y%3]; s=t if s is None else s+t
                n[y]=s
            new.append(n)
        cols=new
    z=arb(0); f=lambda q: z if q is None else q
    Lm=arb_mat([[f(q) for q in r] for r in L]); Rm=arb_mat([[f(cols[j][y]) for j in range(a)] for y in range(Y)])
    st=np.zeros((9,Y,Y))
    for i,x in enumerate(range(X0,X0+9)):
        for y in range(Y):
            st[i,y,y]=wh[(x-1)%3][y%3]
            if y+1<Y: st[i,y,y+1]=wv[(x-1)%3][y%3]
    W0=arb_mat(Y,Y,[arb(1) if i==j else z for i in range(Y) for j in range(Y)])
    for i in range(9): W0=W0*arb_mat([[arb(float(q)) for q in r] for r in st[i]])
    M0=Lm*W0*Rm; Ga=Rm*M0.solve(Lm)
    rad=max(float(Ga[i,j].rad()) for i in range(Y) for j in range(Y)); assert rad<1e-20,rad
    if robust: return _robust(Ga,st,Y,Y0,X0,K,robust)
    G=np.array([[float(Ga[i,j].mid()) for j in range(Y)] for i in range(Y)])
    cf=np.array([sum(1 for j in range(9) if y<Y0+j) for y in range(Y)])
    W00=np.eye(Y)
    for i in range(9): W00=W00@st[i]
    phi=np.zeros(K,complex); cen=round(81*(-(X0+4)/3+2*(Y0+4)/3))
    for k in range(K//2+1):
        t=2*np.pi*k/K; D=np.exp(1j*t*cf); Wt=np.eye(Y,dtype=complex)
        for i in range(9): Wt=(Wt@st[i])*D[None,:]
        phi[k]=np.linalg.det(np.eye(Y)+(Wt-W00)@G)*np.exp(-1j*t*cen)
        if k: phi[K-k]=np.conj(phi[k])
    return np.real(np.fft.fft(phi))/K
def _robust(Ga,st,Y,Y0,X0,K,bits):
    from flint import acb, acb_mat
    ctx.prec=bits; cf=[sum(1 for j in range(9) if y<Y0+j) for y in range(Y)]
    G=acb_mat([[acb(Ga[i,j].mid()) for j in range(Y)] for i in range(Y)])
    cen=round(81*(-(X0+4)/3+2*(Y0+4)/3)); A=arb.pi()*2/K
    def W(k):
        D=[acb(0,A*k*q).exp() for q in cf]; rows=[[acb(0)]*Y for _ in range(Y)]
        for i in range(Y): rows[i][i]=acb(1)
        for s_ in range(9):                      # banded product: column y of new = r[y]*st[y,y]+r[y-1]*st[y-1,y]
            for i in range(Y):
                r=rows[i]; n=[acb(0)]*Y
                for y in range(i,min(Y,i+s_+2)):
                    v=r[y]*float(st[s_,y,y])
                    if y: v+=r[y-1]*float(st[s_,y-1,y])
                    n[y]=v*D[y]
                rows[i]=n
        return acb_mat(rows)
    W0=W(0); I=acb_mat(Y,Y,[acb(1) if i==j else acb(0) for i in range(Y) for j in range(Y)]); phi=np.zeros(K,complex)
    def one(k):
        d=(I+(W(k)-W0)*G).det()*acb(0,-A*k*cen).exp(); assert float(d.real.rad())<1e-9,float(d.real.rad())
        return complex(float(d.real.mid()),float(d.imag.mid()))
    if K==0: return one
    ks=range(K//2+1) if robust_ks is None else robust_ks
    for k in ks:
        phi[k]=one(k)
        if k: phi[K-k]=np.conj(phi[k])
    return phi if robust_ks is not None else np.real(np.fft.fft(phi))/K
robust_ks=None
if __name__=='__main__':
    W=sys.argv[1]; a,b,c,X0,Y0=map(int,sys.argv[2:7]); out=sys.argv[7]; t=time.time()
    wh,wv=np.load(W+'.npy'); p=pmf(wh,wv,a,b,c,X0,Y0)
    np.savetxt(out,np.c_[np.arange(len(p)),p]); print(out,"%.1fs sum %.12f min %.1e"%(time.time()-t,p.sum(),p.min()))
