import sys,math,time
from flint import arb,acb,arb_mat,acb_mat,ctx
ctx.prec=400
def th4(v,b): p=arb.pi(); return 1+2*sum(((-1)**m)*(-p*b*m*m).exp()*(2*p*m*v).cos() for m in range(1,24))
from aztec_macro import tf
def law(n,t,b):
    B_=arb(b[0])/b[1]; T=arb(t[0])/t[1]; c={}
    def w(x,y):
        k=(x%4,y%4)
        if k not in c: q=round(tf(x%4,y%4,0.)*4); c[k]=1/th4(T+arb(q)/4,B_)
        return c[k]
    V=[(x,y) for x in range(-n,n+2) for y in range(-n,n+2) if abs(x-.5)+abs(y-.5)<=n]; V.sort(); Bk={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2==0])}; W={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2])}; N=len(W); K=arb_mat(N,N); cut=[]
    for p in V:
        for q,f,g,sg in (((p[0]+1,p[1]),(p[0],p[1]),(p[0],p[1]-1),1),((p[0],p[1]+1),(p[0],p[1]),(p[0]-1,p[1]),(-1)**(p[0]%2))):
            if q in Bk or q in W:
                bl,wh=(p,q) if p in Bk else (q,p); v=sg*w(*f)*w(*g); K[W[wh],Bk[bl]]=v
                if q[0]==p[0] and p[1]==0 and p[0]<=0: cut.append((W[wh],Bk[bl],v,-(1 if p[0]%2==0 else -1)))
    m=len(cut); R=arb_mat(N,m)
    for j,e in enumerate(cut): R[e[0],j]=1
    X=K.solve(R,algorithm='approx') if False else K.solve(R); M=48; vals=[]
    for r in range(M//2+1):
        z=acb(0,2*arb.pi()*r/M); A=acb_mat(m,m)
        for i,e in enumerate(cut):      # det(I + D K^{-1}) on the cut
            f=((z*e[3]).exp()-1)*e[2]
            for j in range(m): A[i,j]=f*X[e[1],j]+(1 if i==j else 0)
        vals.append(A.det())
    P={}
    for k0_ in range(-9,10):
        k=k0_+n//4
        s=vals[0].real+(vals[M//2]*(-1)**k).real
        for r in range(1,M//2): s+=2*(vals[r]*acb(0,-2*arb.pi()*r*k/M).exp()).real
        P[k0_]=s/M
    return P
if __name__=='__main__':
    for b in ((3,10),(1,2)):
        prev=None
        for n in range(8,33,4):
            t0=time.time(); P=law(n,(1,10),b); k0=max(P,key=lambda k:float(P[k])); lg=lambda v:float(v.log())/math.log(10) if v>0 else float('nan')
            if prev is None: print("b",b,"log10 P(k), n=8:",{k:round(lg(P[k]),1) for k in range(-7,8)})
            else: print("RES b",b,"n",n-4,"->",n,"mode",k0,"log10 rho(k), k=-7..7:"," ".join("%d:%s"%(k,"%.1f"%lg(abs((P[k]/P[k0])/(prev[k]/prev[k0])-1)) if k!=k0 else "*") for k in range(-7,8)),"| %.0fs"%(time.time()-t0),flush=True)
            prev=P
