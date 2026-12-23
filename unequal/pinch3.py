"""Unexpanded weights: W_j = (1/j!) int prod du_i/(2 pi i) G(u_i) prod_{i!=k} Eh(u_i-u_k) / prod_{i,k} Eh(u_i-u_k-1),
u on the closed vertical loop Re u = th (length tau), G(u) = R(u+1)/R(u) = +-prod_k (Eh(q_k,u)/Eh(p_k,u))^{2 a_k}.
Computed as W_j = Th(z)/Th(z+j/2) * [lam^j] det(1+lam S_z), S_z(u,u') = Th(z+(u'+1-u)/2)/(Th(z) Eh(u-u'-1)) G(u') du'/(2 pi i).
The result must not depend on the auxiliary z: this is the check."""
import numpy as np, math
from pinch import P,Q,crit
def eh(u,tau):
    q=np.exp(-np.pi*tau/2); n=np.arange(16); c=(-1.)**n*2*q**((n+.5)**2); m=(2*n+1)*np.pi/2
    return (c*np.sin(m*np.asarray(u,complex)[...,None])).sum(-1)/(c*m).sum()
def Th(v,tau): k=np.arange(-14,15); return np.exp(-(2*np.pi/tau)*(k+np.asarray(v,complex)[...,None])**2).sum(-1)
def W(a,tau,jm=7,n=160,z=.13,shift=0.):
    th=crit(a,tau)[0]+shift; u=th+1j*tau*(np.arange(n)+.5)/n-0j
    lg=sum(2*a[k]*(np.log(eh(u-Q[k],tau))-np.log(eh(u-P[k],tau))) for k in range(3)); G=np.exp(lg)
    d=u[:,None]-u[None,:]; S=Th(z+(1-d)/2,tau)/(Th(z,tau)*eh(d-1,tau))*G[None,:]*tau/(2*np.pi*n)
    i=n//2; sg=np.sign((np.trace(S)/Th(z+.5,tau)*Th(z,tau)).real); ev=np.linalg.eigvals(sg*S); ev=ev[np.argsort(-abs(ev))][:24]
    e=np.zeros(jm+1,complex); e[0]=1
    for x in ev: e[1:]=e[1:]+x*e[:-1]
    return np.array([e[j]*Th(z,tau)/Th(z+j/2,tau) for j in range(jm+1)])
if __name__=="__main__":
    from pinch import T2
    for tau,s in ((.4,(12,12,18)),(.4,(12,12,24)),(.5,(20,20,34)),(.45,(12,18,24)),(.55,(21,29,37))):
        a=((s[1]+s[2])/2,(s[0]+s[2])/2,(s[0]+s[1])/2); print(tau,s,"T2",T2(a,tau)[0][:5])
        for z,n,sh in ((.13,160,0),(.41,160,0),(.13,240,0),(.13,160,.02)): w=W(a,tau,z=z,n=n,shift=sh); print("   z",z,"n",n,"shift",sh,w[:5].real,"im",abs(w[:5].imag/w[:5].real).max().round(12))
