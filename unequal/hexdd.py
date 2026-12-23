"""Hexagon with half-widths A in double-double; X.G(blacks,whites) entries of K^{-1}. Order: (a-b, c) so that the band runs along the long axis."""
import numpy as np,subprocess
from blind import Hx,AL
I3=np.eye(3,dtype=int)
class Hex:
    def __init__(s,h,A):
        s.h,s.A=h,A; R=max(A)+2; n=np.arange(-R,R+1); a,b=np.meshgrid(n,n,indexing='ij'); a=a.ravel();b=b.ravel()
        def pts(t,lo,hi):
            v=np.stack([a,b,t-a-b],1); v=v[np.all([(v[:,k]>=-A[k]+lo)&(v[:,k]<=A[k]+hi) for k in range(3)],0)]; return v[np.lexsort((v[:,2],v[:,0]-v[:,1]))]
        s.W=pts(-1,0,-1); s.B=pts(1,1,0); s.iw={tuple(x):i for i,x in enumerate(s.W.tolist())}; s.ib={tuple(x):i for i,x in enumerate(s.B.tolist())}; r=[];c=[];v=[]
        for i,j in ((0,1),(1,2),(2,0)):
            b_=s.W+I3[i]+I3[j]; ok=np.all([(b_[:,k]>-A[k])&(b_[:,k]<=A[k]) for k in range(3)],0); w=np.where(ok)[0]; r.append(w); c.append(np.array([s.ib[tuple(x)] for x in b_[w].tolist()])); v.append(h.E(AL[i],AL[j])/(h.th(h.t+(s.W[w]+I3[i])@AL)*h.th(h.t+(s.W[w]+I3[j])@AL)))
        s.r,s.c,s.v=(np.concatenate(z) for z in (r,c,v))
    def solve(s,whites,req):   # req: list of (black, index in whites)
        src=np.array([s.iw[tuple(w)] for w in whites]); qb=np.array([s.ib[tuple(b)] for b,_ in req]); qs=np.array([k for _,k in req])
        buf=np.array([len(s.W),len(s.r),len(src),len(req)],np.int32).tobytes()+s.r.astype(np.int32).tobytes()+s.c.astype(np.int32).tobytes()+s.v.astype(float).tobytes()+b''.join(z.astype(np.int32).tobytes() for z in (src,qb,qs)); return np.frombuffer(subprocess.run(['/tmp/banddd'],input=buf,capture_output=True).stdout)
    def K(s,w,b):
        d=np.array(b)-np.array(w); i,j=[k for k in range(3) if d[k]==1]; return s.h.E(AL[i],AL[j])*(1 if (i,j)!=(0,2) else 1)/(s.h.th(s.h.t+(np.array(w)+I3[i])@AL)*s.h.th(s.h.t+(np.array(w)+I3[j])@AL))*(-1 if (i,j)==(0,2) else 1)
    def probs(s,ws):
        req=[];kk=[]
        for q,w in enumerate(ws):
            for i,j in ((0,1),(1,2),(2,0)): b=np.array(w)+I3[i]+I3[j]; req.append((tuple(b),q)); kk.append(s.K(w,b))
        return (s.solve(ws,req)*np.array(kk)).reshape(-1,3)
if __name__=='__main__':
    import sys,time
    tau=float(sys.argv[1]); h=Hx(tau,.1); rg=int(sys.argv[3]); gas=Hex(h,(rg,)*3).probs([(0,-1,0),(1,-2,0),(2,-3,0)])
    for N in map(int,sys.argv[4:]):
        L3=int(round(float(sys.argv[2])*N/2))*2; t0=time.time(); X=Hex(h,(((N+L3)//2,)*2+(N,))); ws=[(m,-m-1,0) for m in range(0,(N+L3)//2,max(1,N//12))]; P=X.probs(ws); print("RES tau",tau,"sides",(N,N,L3),"max|P| %.2f"%abs(P).max(),"dev at m/N:"," ".join("%.2f:%.0e"%(w[0]/N,abs(p-gas[w[0]%3]).max()) for w,p in zip(ws,P)),"time %.0f"%(time.time()-t0),flush=True)
