"""One gas region, any shape. Boundary of the gas region: x(th) with F'+x.l' = F''+x.l'' = 0 on the double oval, c(th) = F_x(th).
Weight phi exists iff c(y)-c(x) < d(y-x) := max_{th'} (y-x).l(th') for all boundary points (G star-shaped/convex case); prints max of (c(y)-c(x)-d)/|x-y|.
Also: least number of critical points of F_x on the oval over a grid of x (claim: >= 4), and sign changes of F."""
import sys; sys.argv=['x']; import numpy as np
from pinch import logEh,F as Fsum,P,Q
AL=np.array([1/6,1/2,5/6])
def tab(a,tau,n=1200):
    u=np.arange(n)*2/n+1j*tau/2; F=Fsum(u,a,tau); q=np.exp(-np.pi*tau); k=np.arange(12); c=(-1.)**k*2*q**((k+.5)**2); m=(2*k+1)*np.pi; l=np.array([np.log(abs((c*np.sin(m*(u-b)[:,None])).sum(1)/(c*m).sum())) for b in AL]); D=lambda f:np.real(np.fft.ifft(np.fft.fft(f)*1j*np.pi*np.fft.fftfreq(n,1/n)*(abs(np.fft.fftfreq(n,1/n))<n/4)))
    return F,l,D
def run(a,tau):
    F,l,D=tab(a,tau); n=len(F); l1,l2=l[0]-l[2],l[1]-l[2]; F1,F2=D(F),D(D(F)); a1,a2,b1,b2=D(l1),D(l2),D(D(l1)),D(D(l2)); det=a1*b2-a2*b1; x=(-F1*b2+a2*F2)/det; y=(-a1*F2+b1*F1)/det; c=F+x*l1+y*l2; sc=int(((F>0)!=(np.roll(F,1)>0)).sum()); s=slice(0,n,8); X=np.stack([x[s],y[s]],1); L=np.stack([l1,l2],1)[:n//2:4]
    dX=X[:,None]-X[None]; d=(dX@L.T).max(2); r=(c[s][:,None]-c[s][None]-d); dist=np.sqrt((dX**2).sum(2)); ok=dist>.02*max(a); w=(r/np.where(ok,dist,1))[ok].max()
    # convexity of the curve / smallest count of critical points
    g=np.linspace(-1,1,41); mn=99
    for s1 in g:
        for s2 in g:
            z=(s1*a[0],s2*a[1],-s1*a[0]-s2*a[1])
            if abs(z[2])<a[2]*.999 and max(abs(s1),abs(s2))<.999: f=F+z[0]*l1+z[1]*l2; mn=min(mn,int(((f>np.roll(f,1))&(f>=np.roll(f,-1))).sum()+((f<np.roll(f,1))&(f<=np.roll(f,-1))).sum()))
    area=.5*abs((x*np.roll(y,-1)-y*np.roll(x,-1)).sum()); mx=F[(F>np.roll(F,1))&(F>=np.roll(F,-1))].min(); return sc,mn,w,mx,(det>0).mean(),area
if __name__=="__main__":
    for tau,shapes in ((.3,((1,1,1),(1,1,.8),(1,1,.74),(1,.9,.8),(1,.8,.75),(1,.8,.7),(1,1,1.4))),(.6,((1,1,1),(1,1,.9),(1,.95,.88),(1,.9,.8),(1,1,.7))),(.9,((1,1,1),(1,.98,.96),(1,1,.9)))):
        for a in shapes: sc,mn,w,mx,dp,ar=run(a,tau); print("tau",tau,"a",a,"| sign changes",sc,"lowest max %.4f"%mx,"| least number of critical points on the oval over x:",mn,"| sup (c(y)-c(x)-d)/|x-y| = %.4f"%w,"| det sign share %.2f"%dp,flush=True)
