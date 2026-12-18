"""Re of the vector of Riemann constants, base p∞,1 (tentacle 8), from Fay's formula
K_j = (1+B_jj)/2 - sum_{l!=j} oint_{A_l} omega_l(P) u_j(P),  u_j(P) continued along A_l from the
divisor point whose absolute Abel image was computed by path integration (abs_run.py)."""
import numpy as np, pickle
from abs_curve_setup import cv, holes, OAinv, ints, kf
from gen_curve import oval_divisor_images
N=4096
_,info=oval_divisor_images(cv,holes,kf,[0],N=N)
uabs={0:np.array([0.01133,0.32755]),1:np.array([0.96061,0.9089])}   # from abs_run (tent 8), ovals 0,1
k=np.fft.fftfreq(N,1.0/N)
Kre=np.full(2,0.5)
for jh,pos,_ in info[0]:
    phis,r1,r2,sz,sw=cv.oval(holes[jh],N); z,w=sz*np.exp(r1),sw*np.exp(r2)
    dz=z*np.real(np.fft.ifft(1j*k*np.fft.fft(r1))); Pw=cv.Pw(z,w)
    f=np.array([z**a*w**b/(z*w*Pw)*dz for (a,b) in ints]).real*(2*np.pi/N)   # [form, phi] increments
    om=(f.T@OAinv)                                   # [phi, comp], sums to A-periods
    print("oval",jh,"A-periods of normalised forms:",om.sum(0).round(6))
    F=np.cumsum(om,0)-om/2
    Fd=np.interp(pos, np.arange(N), F[:,0]), np.interp(pos,np.arange(N),F[:,1])
    u=uabs[jh][None,:]+F-np.array(Fd)[None,:]
    lsign=np.sign(om[:,jh].sum())
    for j in range(2):
        if j==jh: continue
        I=lsign*(om[:,jh]*u[:,j]).sum()
        Kre[j]-=I; print(" contribution to K_%d: -%.5f"%(j,I))
print("Re K (base p∞,1) =",(Kre%1).round(5))
