from twogas import *
import sys
M=24; xs=2*np.pi*np.arange(M)/M; Id=np.eye
def cutdata(h,A,faces):   # faces along (m,-m,0); cut from each face outward to the nearer end. returns Kc,Gsub,labels
    W,B,K,I=build(h,A); iw={tuple(w):i for i,w in enumerate(W)}; ib={tuple(b):i for i,b in enumerate(B)}; E=[];lab=[]
    for s,m in enumerate(faces):
        r=range(m,3*max(A)) if (m>0 or (m==0)) else range(m-1,-3*max(A),-1)
        for j in r:
            w=(j,-j-1,0); b=(j+1,-j,0)
            if w in iw and b in ib: E.append((iw[w],ib[b])); lab.append((s,1 if m>=0 else -1))
    rows=sorted({e[0] for e in E}); R=np.zeros((len(W),len(rows))); R[rows,range(len(rows))]=1; G=np.linalg.solve(K,R); T=np.array([[K[r,c]*G[c,rows.index(r2)] for r2,_ in E] for r,c in E]); return T,lab
def cf(T,lab,x):  # x: tuple of twists; orientation sign so that both heights are measured with the same orientation
    d=np.array([np.exp(1j*sg*x[s])-1 for s,sg in lab]); return np.linalg.det(Id(len(T))+d[:,None]*T)
def gasC(h):
    T,lab=cutdata(h,(15,)*3,[0]); z=-h.t+15/2; z-=round(z); return np.array([cf(T,lab,(x,))/(h.Th(z,-1j*x)/h.Th(z)) for x in xs])
def fit(G):
    k=np.array(np.unravel_index(np.argmax(G),G.shape)); pts=[];y=[]
    for a in range(-6,7):
        for b in range(-6,7):
            g=G[(k[0]+a)%M,(k[1]+b)%M]
            if g>1e-3*G.max(): pts.append((a,b)); y.append(np.log(g/G.max()))
    p=np.array(pts,float); y=np.array(y); X=np.c_[np.ones(len(p)),p,-.5*p[:,0]**2,-.5*p[:,1]**2,-p[:,0]*p[:,1]]; w=np.exp(y/4); s=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]; Q=np.array([[s[3],s[5]],[s[5],s[4]]]); return len(p),abs(X@s-y).max(),Q,np.linalg.solve(Q,-s[1:3])
if __name__=='__main__':
    tau=float(sys.argv[1])
    for t in (.1,.27):
        h=Hx(tau,t); C=gasC(h); print("RES tau",tau,"t",t,"min |C| %.3f"%abs(C).min())
        for N,m in ((8,9),(12,15),(16,18),(20,24)):
            A=(3*N//2,3*N//2,N); T,lab=cutdata(h,A,[-m,m]); F=np.array([[cf(T,lab,(x,y)) for y in xs] for x in xs]); H=np.fft.fft2(F/np.outer(C,C))/M**2; G=np.real(H); n,mis,Q,z=fit(G); g1=G.sum(1);g2=G.sum(0); ind=abs(G-np.outer(g1,g2)).sum()/2
            print("RES  N",N,"m",m,"points %d misfit %.4f"%(n,mis),"Q11 %.4f Q22 %.4f Q12 %.4f"%(Q[0,0],Q[1,1],Q[0,1]),"z",np.round((z+.5)%1-.5,3),"| most negative G/max %.0e, imag %.0e | TV from independent %.3f"%(G.min()/G.max(),abs(H.imag).max()/G.max(),ind),flush=True)
