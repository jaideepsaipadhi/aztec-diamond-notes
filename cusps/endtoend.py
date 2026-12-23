"""End-to-end test of Theorem N on actual (2 x 3)-periodic Aztec weights (genus 2). No theta functions, no sign choices.
Forward: apices P_m=(Z,vartheta) by integrating f Q g dz and f Q gbar dz (definitions (1.5)-(1.7),(5.4),(5.5) of 2508.04938) over the loop gamma_m through A_{0,1} (z>1, w>1; first half in the lower half plane) and A_m.
Backward, from P_m, the curve and a only: eta_{q',p'} = b_{q',p'} + x_{q',p'}.phi, b explicit with residue 1 at q', -1 at p', phi_k=z^k dz/Y, Y=(w-1/w)(z-1)^3; x real from the apices; zero divisors on the ovals; D_{q0}, D'_{p0} by comparing q0 and qinf.
Truth: D'_{p0} = zeros of the first column of Q (Phi_21=0, w=Phi_22); D_{q0} = zeros of (1,-1/alpha_1)Q. Both encode t (Prop. 5.19)."""
import numpy as np
from scipy.optimize import brentq
def Phi(z,al,be):
    z=np.asarray(z,complex); M=np.zeros(z.shape+(2,2),complex); M[...,0,0]=M[...,1,1]=1
    for a,b in zip(al,be):
        A=np.empty_like(M); A[...,0,0]=1;A[...,0,1]=1/(a*z);A[...,1,0]=a;A[...,1,1]=1; B=np.empty_like(M); B[...,0,0]=1;B[...,0,1]=1/(b*z);B[...,1,0]=b;B[...,1,1]=1; M=M@A@B/(1-1/z)[...,None,None]
    return M
def run(al,be,n=20000):
    al,be=np.array(al),np.array(be); a=np.sqrt(al[0]/be[-1]); s=np.sqrt(a*a+1); tr=lambda z:np.trace(Phi(z,al,be),axis1=-2,axis2=-1); d=np.prod([(1+al[m]/be[m-1])*(1+be[m]/al[m]) for m in range(3)])
    x=-np.exp(np.linspace(-9,9,400001)); D=(tr(x).real)**2-4; k=np.where(D[1:]*D[:-1]<0)[0]; br=sorted(brentq(lambda y:tr(np.array(y)).real**2-4,x[i+1],x[i]) for i in k)
    # ovals: intervals with Tr^2>4 bounded by branch points
    ov=[(l,r) for l,r in zip(br[:-1],br[1:]) if tr(np.array((l+r)/2)).real**2>4]
    if len(ov)!=2: return None
    def loop(zm,c=2.):
        th=np.linspace(-np.pi,np.pi,n+1); z=(c+zm)/2+(c-zm)/2*np.exp(1j*th); T=tr(z); R=np.sqrt(T*T-4); w=(T+R)/2; mid=n//2
        if abs(w[mid])<1: w[mid]=1/w[mid]
        for rng in (range(mid+1,n+1),range(mid-1,-1,-1)):
            st=1 if rng.step>0 else -1
            for i in rng:
                if abs(w[i]-w[i-st])>abs(1/w[i]-w[i-st]): w[i]=1/w[i]
        return th,z,w
    sa=np.sqrt(al[0]*be[-1]); fac=np.sqrt(a+1j)*(1j-a); Ps=[]; F=np.zeros((2,2)); Bb={}
    b={('q0','p0'):lambda z,Y:.5/(z-1)*(1/z-d/Y),('q8','p0'):lambda z,Y:.5/(z-1)*(1/z+d/Y),('q0','p8'):lambda z,Y:.5/(z-1)*(1-d/Y),('q8','p8'):lambda z,Y:.5/(z-1)*(1+d/Y)}
    simp=lambda y,h:h/3*(y[0]+y[-1]+4*y[1:-1:2].sum()+2*y[2:-1:2].sum())
    for m,(l,r) in enumerate(ov):
        th,z,w=loop(-np.sqrt(l*r)); dz=1j*(z-(z[0]+z[n//2])/2); M=Phi(z,al,be); h=th[1]-th[0]; den=w-1/w
        adj=np.empty_like(M); adj[:,0,0]=w-M[:,1,1]; adj[:,1,1]=w-M[:,0,0]; adj[:,0,1]=M[:,0,1]; adj[:,1,0]=M[:,1,0]; Q=adj/den[:,None,None]
        f=fac/(z-1); row=np.stack([1j*sa*f,f],1); g1=np.sqrt(a-1j); col=np.stack([1j/sa/z*g1,g1+0*z],1); colb=np.stack([-1j/sa/z*np.conj(g1),np.conj(g1)+0*z],1)
        Zm=2*a*s+simp(np.einsum('ni,nij,nj->n',row,Q,col)*dz,h)/(2j*np.pi); tm=simp(np.einsum('ni,nij,nj->n',row,Q,colb)*dz,h)/(2j*np.pi); Ps.append((Zm,tm)); Y=den*(z-1)**3
        for j in (0,1): F[m,j]=(simp(z**j/Y*dz,h)).imag
        for key,fn in b.items(): Bb[key,m]=simp(fn(z,Y)*dz,h)
    cZ={('q0','p0'):a*s,('q0','p8'):1j*s,('q8','p0'):-1j*s,('q8','p8'):-a*s}; ct={('q0','p0'):-a*(a+1j),('q0','p8'):1j*(a+1j),('q8','p0'):1j*(a+1j),('q8','p8'):-a*(a+1j)}
    vZ=np.array([(Ps[m][0]-2*a*s-sum(cZ[k]*Bb[k,m] for k in b)/(2j*np.pi))*2*np.pi/s for m in (0,1)]); vt=np.array([(Ps[m][1]-sum(ct[k]*Bb[k,m] for k in b)/(2j*np.pi))*2*np.pi/(a+1j) for m in (0,1)])
    sol=lambda v:np.linalg.solve(F,v); x1=sol(vZ.real)/a; x2=sol(vZ.imag); y1=-sol(vt.real)/a; y2=sol(vt.imag); X={('q0','p0'):(x1+y1)/2,('q0','p8'):(x2+y2)/2,('q8','p0'):(y2-x2)/2}
    def zeros(key):          # on each oval: list of (z, sign of w sheet: |w|>1 -> +1)
        o=[]
        for l,r in ov:
            q=[]
            for sh in (1,-1):
                def fun(z):
                    T=tr(np.array(z)).real; R=np.sqrt(max(T*T-4,0.)); w=(T+np.sign(T)*sh*R)/2; Y=(w-1/w)*(z-1)**3; return (b[key](z,Y)+X[key]@np.array([1,z])/Y)*Y
                zz=l+(r-l)*(1-np.cos(np.linspace(0,np.pi,4001)))/2; zz[0]=l;zz[-1]=r; v=np.array([fun(t) for t in zz]); q+=[(brentq(fun,zz[i],zz[i+1]),sh) for i in np.where(v[1:]*v[:-1]<0)[0]]
            o.append(q)
        return o
    A,C=zeros(('q0','p0')),zeros(('q8','p0')); dist=lambda u,v:abs(u[0]-v[0]) if u[1]==v[1] else abs(u[0]-v[0])+min(abs(u[0]-e) for L in ov for e in L); rec=[]
    for i in (0,1):
        if len(A[i])!=2 or len(C[i])!=2: return ('zeros',[len(q) for q in A+C])
        c=[min(dist(p,q) for q in C[i]) for p in A[i]]; k=int(np.argmin(c)); rec.append((A[i][k],A[i][1-k],c[k]))
    # truth
    def sheet(z,w): return 1 if abs(w)>1 else -1
    P=lambda z:Phi(np.array(z),al,be); tc=[];tr_=[]
    for l,r in ov:
        g=lambda z:P(z)[1,0].real; z0=brentq(g,l,r); tc.append((z0,sheet(z0,P(z0)[1,1].real)))
        # row v=(1,-1/al1): v adj=0 <=> v is the other eigen-direction: v Phi parallel v
        u=lambda z:(np.array([1,-1/al[0]])@P(z).real)@np.array([1/al[0],1.]); z1=brentq(u,l,r); lam=(np.array([1,-1/al[0]])@P(z1).real)[0]; tr_.append((z1,sheet(z1,lam)))   # v is left eigenvector with eigenvalue lam; vQ=0 on the other sheet
    return a,Ps,rec,tc,[(z,-e) for z,e in tr_],ov
if __name__=='__main__':
    rng=np.random.default_rng(3); worst=0; good=0; tried=0
    while good<12 and tried<60:
        tried+=1; al=np.exp(rng.normal(0,.9,3)); be=np.exp(rng.normal(0,.9,3)); be*=(al.prod()/be.prod())**(1/3)
        try: o=run(al,be)
        except ValueError as e: print("skipped:",e); continue
        if o is None: continue
        if o[0]=='zeros': print("unexpected zero count",o[1]); continue
        a,Ps,rec,tc,tr_,ov=o; good+=1; e1=max(abs(r[0][0]-t[0])/(ov[i][1]-ov[i][0])+(r[0][1]!=t[1]) for i,(r,t) in enumerate(zip(rec,tc))); e2=max(abs(r[1][0]-t[0])/(ov[i][1]-ov[i][0])+(r[1][1]!=t[1]) for i,(r,t) in enumerate(zip(rec,tr_))); worst=max(worst,e1,e2)
        print("al",np.round(al,3),"be",np.round(be,3),"| P_1 Z=%.4f%+.4fi th=%.4f%+.4fi"%(Ps[0][0].real,Ps[0][0].imag,Ps[0][1].real,Ps[0][1].imag),"| rel. error: zeros of column 1 of Q %.0e, D_q0 %.0e"%(e1,e2),flush=True)
    print("cases",good,"of",tried,"tried; worst error %.1e"%worst)
