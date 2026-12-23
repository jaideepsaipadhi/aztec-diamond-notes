"""Edge of (T'): F_0 on the oval O_1 relative to c0. val(c0) = (max F_0 on O_1, min) with F_0(c0)=0; reach iff both signs. On vertical lines of c0 find where reach changes (max=0 or min=0) and print the margins of the three level directions there (from both sides); and the margins where nothing is reached."""
import numpy as np,sys
from tscan import data,BM,AL
def mm(s,c0,n=2000):       # F_0 on the oval by integrating omega vertically from c0 to the oval
    f=c0.real; L=s.tau/2-c0.imag; t=(np.arange(400)+.5)/400; u=c0+1j*L*t**2; w=2*t*L*1j/400
    x=(np.arange(n)+.5)/n; uo=x+1j*s.tau/2; e=s.t1(uo-f)/s.sq(uo,c0); wo=np.real(e/e[np.argmax(abs(e))]); G=np.array([np.ones(n)]+[np.real(s.L(uo-a)-s.L(uo-f)) for a in AL]); gc=np.array([1.]+[s.L(c0-a)-s.L(c0-f) for a in AL]); A=np.array([gc.real,gc.imag,G@wo/n]); A/=np.linalg.norm(A,axis=1)[:,None]; v=np.linalg.svd(A)[2][-1]
    g=lambda u: v[0]+sum(v[k+1]*(s.L(u-a)-s.L(u-f)) for k,a in enumerate(AL))
    P=np.concatenate([u,[c0.real+1j*s.tau/2],c0.real+1j*s.tau/2+(np.arange(n)+.5)/n]); q=s.sq(P,c0); om=s.t1(P-f)/q*g(P); I=(om[:400]*w).sum().real; X=np.cumsum(om[401:].real)/n; X=np.concatenate([[0],X[:-1]]); F=I+X; return F.max(),F.min(),abs(X[-1]+om[-1].real/n)/np.ptp(F),abs(om[401:].imag).max()/abs(om[401:]).max()
if __name__=='__main__':
    for tau in map(float,sys.argv[1:]):
        s=BM(tau); mt=9e9;off=[];on=[];res=0;ed=[]
        for x in np.arange(24)/72+.003:
            prev=None
            for y in np.linspace(.03,.97,48):
                M,m,r1,r2=mm(s,x+.5j*y*tau,800); res=max(res,r1,r2); re_=M>0>m; o=max(q[1] for q in data(s,x+.5j*y*tau,300)) ; (on if re_ else off).append(o)
                if prev is not None and prev[0]!=re_:
                    a,b=prev[1],y
                    for _ in range(18):
                        c=(a+b)/2; M,m,_,_=mm(s,x+.5j*c*tau,800); a,b=(c,b) if (M>0>m)==prev[0] else (a,c)
                    q=sorted([t[1] for t in data(s,x+.5j*a*tau,1500)])[::-1]; ed.append((round(q[0],3),round(x,3),round(a,3)))
                prev=(re_,y)
        print("RES tau",tau,"reach",len(on),"not",len(off),"| best margin: reach min %.3f"%min(on),"; not reached: min %.3f max %.3f"%((min(off),max(off)) if off else (0,0)),"| on the edge (margin,x,height):",sorted(ed)[:3],"...",sorted(ed)[-2:],"| check %.1e"%res,flush=True)
