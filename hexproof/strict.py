"""Strict space-likeness of S_z. A_i=eps_i S(p_i,u), B_j=del_j S(u,q_j), S(x,y)=Th(z+(y-x)/2)/Eh(x,y), eps=(+,-,-), del=(+,+,-).
1 M_ij=A-B gauge signs; dD_ij/du = const A_iB_j/M_ij. 2 metric = const*(|A_w|^2-|A_wbar|^2)(|B_w|^2-|B_wbar|^2).
3 f=sum r_i A_i, sum r=0: two zeros on the outer oval, one on the inner. 4 T is one-to-one onto the hexagon: orientation and area of a fine mesh."""
import numpy as np
from hexsurf import p_,q_,L,md
from hexinv import Hx
w=np.exp(2j*np.pi/3); rng=np.random.default_rng(1); eps=(1,-1,-1); de=(1,1,-1)
for tau,z in ((.3,.27),(.3,.637),(.6,.41),(1.,.9),(2.,.33)):
    h=Hx(tau,0.); S=lambda x,y:h.Th(z+(y-x)/2)/h.Eh(x,y); A=lambda u:np.array([eps[i]*S(p_[i],u) for i in range(3)]); B=lambda u:np.array([de[j]*S(u,q_[j]) for j in range(3)])
    a1=h.Th(z+1/6)/abs(h.Eh(0,1/3)); a2=h.Th(z-1/6)/abs(h.Eh(0,1/3)); be=-h.Th(z+.5)/abs(h.Eh(0,1.)); M=np.array([[be,a1,a2],[a2,be,a1],[a1,a2,be]]); M2=np.array([[eps[i]*de[j]*S(p_[i],q_[j]) for j in range(3)] for i in range(3)]); mu=be+a1*w+a2*w*w
    D=lambda c:np.array([[-(np.angle(h.Eh(p_[i],c))-np.angle(h.Eh(q_[j],c)))/np.pi+(L(tau,z+(q_[j]-p_[i])/2)-L(tau,z))*c.imag/(2*np.pi) for j in range(3)] for i in range(3)])
    e=1e-5; r1=[]; r2=[]; sg=[]
    for _ in range(200):
        c=2*rng.random()+1j*tau/2*rng.uniform(.03,.97); gx=md(D(c+e)-D(c-e))/(2*e); gy=md(D(c+1j*e)-D(c-1j*e))/(2*e); du=(gx-1j*gy)/2; a,b=A(c),B(c); k=M*du/np.outer(a,b); r1.append(k.ravel()); wa=abs(a@w**np.arange(3))**2-abs(a@w**-np.arange(3.))**2; wb=abs(b@w**np.arange(3))**2-abs(b@w**-np.arange(3.))**2
        cT=np.array([[mu*w**(i+j)*M[i,j] for j in range(3)] for i in range(3)]); cO=np.array([[np.conj(mu*w**i)*w**j*M[i,j] for j in range(3)] for i in range(3)]); G=abs((cT*gx).sum())**2+abs((cT*gy).sum())**2-abs((cO*gx).sum())**2-abs((cO*gy).sum())**2; r2.append(G/(wa*wb)/abs(mu)**2); sg.append((np.sign(wa),np.sign(wb)))
    r1=np.array(r1); r2=np.array(r2); print("RES tau",tau,"z",z,"| gauge %.0e"%abs(M-M2).max(),"| factorisation spread %.0e"%(abs(r1-r1.mean()).max()/abs(r1.mean())),"const",np.round(r1.mean(),4),"| metric/product spread %.0e"%(abs(r2/r2.mean()-1).max()),"const %.4f"%r2.mean(),"| signs",set(sg))
    out=[];th=np.linspace(0,2,4001)[:-1]+1.3e-4
    for _ in range(200):
        r=rng.normal(size=3); r-=r.mean(); r/=np.linalg.norm(r)
        def cnt(u,poles,X):
            f=r@np.array([X(v) for v in [u]][0]); f=f/f[np.argmax(abs(f))]; g=np.append(np.real(f),-np.real(f[0])); ch=(g[1:]*g[:-1]<0); return ch.sum()-poles, abs(np.imag(f)).max()/1
        for X in (A,B): n0,_=cnt(th+0j,3,X); n1,im=cnt(th+1j*tau/2,0,X); out.append((n0,n1,im<1e-6))
    print("RES    zeros (outer, inner, real up to a phase):",{k:out.count(k) for k in set(out)})
    # 4 mesh: exact continuous branch of D by integration of factorised derivative along the angular direction is avoided: use wrapped differences
    n1,n2=1200,60; ang=(np.arange(n1)+.5)*2/n1; y=tau/2*(1-np.cos(np.linspace(.001,np.pi-.001,n2)))/2; TT=[]
    U=ang[None,:]+1j*y[:,None]; ph=lambda x:np.angle(h.Eh(x,U)); DD=np.array([[-(ph(p_[i])-ph(q_[j]))/np.pi+(L(tau,z+(q_[j]-p_[i])/2)-L(tau,z))*U.imag/(2*np.pi) for j in range(3)] for i in range(3)])
    dif=lambda ax:np.einsum('ij,ijab->ab',cT,md(np.roll(DD,-1,ax+2)-DD)); dx=dif(1); dy=dif(0)[:-1]; ar=.5*np.imag(np.conj(dx[:-1])*dy+np.conj(-dx[1:])*(-dy[:, (np.arange(n1)+1)%n1])); hexa=0
    V=[0]; 
    for i in range(3): V.append(V[-1]+mu**2*w**(2*(2*i)%3 if False else 0))
    # polygon: equal sides |mu|^2, interior angles 120+-2phi: area = 3*sqrt3/2*s^2*... computed from edge vectors
    s=abs(mu)**2; phi=np.angle(-mu); al=[2*np.pi/3+2*phi,2*np.pi/3-2*phi]*3; d=0; P=[0]
    for t in al: P.append(P[-1]+s*np.exp(1j*d)); d+=np.pi-t
    Ar=abs(.5*sum((np.conj(P[k])*P[k+1]).imag for k in range(6)))
    print("RES    mesh: cells of negative area %d of %d, area/polygon area %.4f, phi %.1f deg"%(min((ar<0).sum(),(ar>0).sum()),ar.size,abs(ar.sum())/Ar,np.degrees(phi)),flush=True)
