"""Limiting hexagon surface S_z: T=-sum mu w^{i+j} M_ij D_ij, O=-sum conj(mu w^i) w^j M_ij D_ij, M circulant: beta=-Th(z+1/2)/Eh(1), a_1=Th(z+1/6)/Eh(1/3) (j=i+1), a_2=Th(z-1/6)/Eh(1/3) (j=i-1).
Random points of the upper half: conformality defect, min eigenvalue of |dT|^2-|dO|^2 (relative), sign of Jac T, zeros of F=sum w^j F_j inside (winding of |F|/|F*|): report max |F*/F| or min."""
import numpy as np
from hexsurf import p_,q_,L,md
from hexinv import Hx
w=np.exp(2j*np.pi/3); rng=np.random.default_rng(0)
for tau in (.3,.6,.85,1.5):
    h=Hx(tau,0.)
    for z in rng.random(4):
        be=-h.Th(z+.5)/abs(h.Eh(0,1.)); a1=h.Th(z+1/6)/abs(h.Eh(0,1/3)); a2=h.Th(z-1/6)/abs(h.Eh(0,1/3)); M=np.array([[be,a1,a2],[a2,be,a1],[a1,a2,be]]); mu=be+a1*w+a2*w*w
        cT=np.array([[mu*w**(i+j)*M[i,j] for j in range(3)] for i in range(3)])/abs(mu)**2; cO=np.array([[np.conj(mu*w**i)*w**j*M[i,j] for j in range(3)] for i in range(3)])/abs(mu)**2
        D=lambda c:np.array([[-(np.angle(h.Eh(p_[i],c))-np.angle(h.Eh(q_[j],c)))/np.pi+(L(tau,z+(q_[j]-p_[i])/2)-L(tau,z))*c.imag/(2*np.pi) for j in range(3)] for i in range(3)])
        mn=[];cf=[];jc=[];e=1e-5
        for _ in range(400):
            c=2*rng.random()+1j*tau/2*rng.uniform(.02,.98); g=[md(D(c+e)-D(c-e))/(2*e),md(D(c+1j*e)-D(c-1j*e))/(2*e)]; dT=np.array([(cT*x).sum() for x in g]); dO=np.array([(cO*x).sum() for x in g]); G=np.real(np.outer(dT,dT.conj())-np.outer(dO,dO.conj())); n=(abs(dT)**2).sum(); mn.append(np.linalg.eigvalsh(G)[0]/n); cf.append((abs(G[0,0]-G[1,1])+2*abs(G[0,1]))/n); jc.append((np.conj(dT[0])*dT[1]).imag/n)
        print("RES tau",tau,"z %.3f phi %.1f"%(z,np.degrees(np.angle(-mu))),"conformality %.0e"%max(cf),"min form %.1e"%min(mn),"Jac T in [%.3f,%.3f]"%(min(jc),max(jc)))
