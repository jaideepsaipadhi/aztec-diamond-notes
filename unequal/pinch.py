"""Threshold ('one path at a time'): parameters of the prediction in pinch.md.
F(u)=sum_k a_k log|Eh(p_k,u)/Eh(q_k,u)| on the inner oval of the double cover (total exponents a_k = half-widths, integers or half integers), odd under u->u+1.
th = local maximum with the smallest |F| (its partner th+1 is a minimum).  T_j = G(j+1)^2 (2 pi)^-j (e1^2 |F''(th)|)^(-j^2) e^{-2 F(th) j},  e1=|Eh(0,1)|, Eh'(0)=1."""
import numpy as np,math
P=(7/6,1/2,11/6); Q=(1/6,3/2,5/6)
def logEh(u,tau):     # log|th1((u)/2 | i tau/2)|, normalised to derivative 1 at 0
    q=np.exp(-np.pi*tau/2); n=np.arange(14); c=(-1.)**n*2*q**((n+.5)**2); m=(2*n+1)*np.pi/2; return np.log(abs((c*np.sin(m*np.asarray(u,complex)[...,None])).sum(-1)/(c*m).sum()))
def F(u,a,tau): return sum(a[k]*(logEh(u-P[k],tau)-logEh(u-Q[k],tau)) for k in range(3))
def crit(a,tau,n=6000):
    x=np.arange(n)*2/n; f=F(x+1j*tau/2,a,tau); mx=np.where((f>np.roll(f,1))&(f>=np.roll(f,-1)))[0]; k=mx[abs(f[mx]).argmin()]; h=2/n*4; g=lambda s:float(F(np.array([x[k]+s+1j*tau/2]),a,tau)[0]); d2=(g(h)-2*g(0)+g(-h))/h**2; d1=(g(h)-g(-h))/(2*h); s=-d1/d2; return x[k]+s,g(s),d2,len(mx),np.sort(f[mx])
def T(a,tau,jm=7):
    th,f,d2,nm,_=crit(a,tau); e1=math.exp(float(logEh(np.array([1.]),tau)[0])); G=[1.]; 
    for j in range(jm): G.append(G[-1]*math.gamma(j+1))
    return np.array([G[j]**2*(2*np.pi)**-j*(e1**2*abs(d2))**(-j*j)*np.exp(-2*f*j) for j in range(jm+1)]),th,f,d2,e1
def T2(a,tau,jm=7):     # corrected: one Selberg integral (the points near th+1 are the images of the points near th)
    th,f,d2,nm,_=crit(a,tau); e1=math.exp(float(logEh(np.array([1.]),tau)[0])); G=[1.]
    for j in range(jm): G.append(G[-1]*math.gamma(j+1))
    return np.array([G[j]*(2*np.pi)**(-j/2)*(2*e1**2*abs(d2))**(-j*j/2)*np.exp(-2*f*j) for j in range(jm+1)]),th,f,d2,e1
if __name__=='__main__':
    for tau in (.3,.4,.5):
        for n in (8,12,16,20,24,30):
            o=[]
            for m in range(n+1,2*n+2):
                if (n+m)%2: continue
                a=((n+m)/2,(n+m)/2,n); t_,th,f,d2,e1=T(a,tau); p=t_/t_.sum(); o.append((abs(f),m,f,d2,p[:4]))
            o.sort(key=lambda r:r[0]); print("RES tau",tau,"sides (n,n,m) n",n," | ".join("m=%d F=%.2f F''=%.0f weights j=0..3 %s"%(m,f,d2,np.round(p,3)) for _,m,f,d2,p in sorted(o[:3],key=lambda r:r[1])),flush=True)
