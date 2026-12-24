"""As windowR.py for the regular hexagon, one angle per family. V_z(u) = log|R(u)| + z.l(u) + lam1 u on the inner oval of the double cover (u mod 2), z=(x1,x2,-x1-x2). delta = lam1 tau/(2 pi) (force lam=2 lam1).
 Window: hexagon max|x_i| <= rho."""
import sys,math,numpy as np
sys.argv=['x']; from pinch import F
n=6000; u=np.arange(n)*2/n; AL=(1/6,1/2,5/6)
def lE(v,tau): q=math.exp(-math.pi*tau); th=sum(2*(-1)**m*q**((m+.5)**2)*np.sin((2*m+1)*np.pi*(v+1j*tau/2)) for m in range(12)); return np.log(abs(th))
def setup(tau):
    V0=F(u+1j*tau/2,(1.,1.,1.),tau); l=[lE(u-a,tau) for a in AL]; return V0,l[0]-l[2],l[1]-l[2]
D=lambda f:(np.roll(f,-1)-np.roll(f,1))/(4/n)
def test(tau,delta,rho,step=40):
    V0,V1,V2=setup(tau); lam=2*math.pi*delta/tau; f0,f1,f2=D(V0)+lam,D(V1),D(V2); g0,g1,g2=D(D(V0)),D(f1),D(f2); det=f1*g2-f2*g1; ok=abs(det)>1e-9
    x=(-f0*g2+f2*g0)/det; y=(-f1*g0+f0*g1)/det; g=V0+x*V1+y*V2+lam*u; s=slice(None,None,step); X,Y,g=x[s],y[s],g[s]; m=len(X); dx,dy=X[None]-X[:,None],Y[None]-Y[:,None]; I,J=np.meshgrid(np.arange(m),np.arange(m),indexing='ij')
    H=lambda a,b:np.stack([(a*V1[k]+b*V2[k]) for k in range(0,n//2,25)]).max(0); per=2*lam; dg=np.where(J>=I,g[None]-g[:,None],g[None]+per-g[:,None]); area=.5*np.sum(X*np.roll(Y,-1)-Y*np.roll(X,-1))
    C=[(rho,-rho),(rho,0),(0,rho),(-rho,rho),(-rho,0),(0,-rho)]; cs=[dx*(cy-Y[:,None])-dy*(cx-X[:,None]) for cx,cy in C]; wrong=(np.maximum.reduce(cs)>0) if area<0 else (np.minimum.reduce(cs)<0); ins=np.ones((m,m),bool)
    for q in (.02,.1,.25,.5,.75,.9,.98):
        px,py=X[:,None]+q*dx,Y[:,None]+q*dy; f=f0[None,None,::8]+px[...,None]*f1[::8]+py[...,None]*f2[::8]; ins&=(np.sum(np.sign(f)!=np.sign(np.roll(f,1,-1)),-1)>=6)
    o=I!=J; per_=sum(H(np.array(C[(k+1)%6][0]-C[k][0]),np.array(C[(k+1)%6][1]-C[k][1])) for k in range(6)); return (H(dx,dy)-dg)[o&~wrong&ins].min(),(H(-dx,-dy)+dg)[o&~wrong&ins].min(),per_*tau/4/math.pi,int((o&~wrong&ins).sum())
for tau in (.3,.5):
    for rho in (.1,.25): r=[test(tau,d,rho) for d in (0,.01,.02,.04,.06)]; print("tau",tau,"rho",rho,"perimeter bound for delta %.4f"%r[0][2],"pairs",r[0][3],"| slack at delta=0,.01,.02,.04,.06:"," ".join("%.1e/%.1e"%v[:2] for v in r),flush=True)
