"""(i) a_n^2 formula in genus 2. (ii) genus 1: exact finite-n formula behind Theorem R: Delta(f)-Delta(f') = [J(f)-J(f')]/S(x,y), J(f)=double integral of e^{F_f(eta)-F_f(zeta)} S(zeta,y)S(x,eta) H_f(zeta,eta),
H_f = th(t+d(f)+eta-zeta)/(th(t+d(f))E(zeta,eta)), exact integer exponents, zeta and eta on circles round angles (chosen by search, signs too), evaluated for small n."""
import itertools,numpy as np
from liquid2 import *
from liquid import th
if __name__=='__main__':
    g=G2()
    for n in (12,24):
        _,c=table(g,n,400); z=zn(g,n); S=lambda x,y:th(g,z-g.uu[x]+g.uu[y])/float(np.real(g.E(g.ang[x],g.ang[y]+0j))); print("a_n^2 genus 2, n",n,"exact %.6f formula %.6f"%(-c,-S(0,3)*S(2,1)/(S(0,1)*S(2,3))),flush=True)
    g=G1(); w=g.w; n=3; H,_=table(g,n,300); z=float(zn(g,n)[0]); M=240; ph=np.exp(2j*np.pi*(np.arange(M)+.5)/M)
    S=lambda x,y:w.th(z-x+y)/(w.th(z)*w.E(x,y))
    def J(I,Jr,x,y,ce,cz,r1,r2):       # face (i=I odd/even...) exponents from fock.ex at the face
        ex=w.ex(I,Jr,n); d=sum(a*b for a,b in zip(w.ex(I,Jr,0),g.ang)); et=ce+r1*ph; ze=cz+r2*ph; P=lambda u:np.prod([w.E(a,u)**float(m) for a,m in zip(g.ang,ex)],0)
        A=P(et)*S(x,et)*r1*ph/M; B=S(ze,y)/P(ze)*r2*ph/M; E=et[None,:]-ze[:,None]; return (B[:,None]*(w.th(w.t+d+E)/(w.th(w.t+d)*w.E(ze[:,None],et[None,:])))*A[None,:]).sum()/S(x,y)
    faces=[(I,Jj) for I in (2,3) for Jj in range(2,6) if (I+Jj)%2==1]; ang=g.ang
    for m,(xi,yi) in enumerate(XY):
        x,y=ang[xi],ang[yi]; best=[]
        dH=[]; 
        for I,Jj in faces: dH.append(H[I,Jj-1,m])
        for ce,cz in itertools.product(ang,ang):
            for r1,r2 in ((.04,.07),(.07,.04)):
                v=np.array([J(I,Jj,x,y,ce,cz,r1,r2) for I,Jj in faces]); 
                for s in (1,-1): e=s*v-np.array(dH); best.append((abs(e-e[0]).max(),ce,cz,s))
        best.sort(key=lambda b:b[0]); print("pair",m,"best single-circle representation: residual %.1e"%best[0][0],best[0][1:],"next %.1e"%best[1][0],flush=True)
