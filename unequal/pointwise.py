"""REGISTERED 03:10: direct test of the pointwise law. mu = law of S_F (window m = N/4, regular hexagon tau .5, t .1, tilt l = .37) from exact
E e^{(l+iy)S_F} on a y-grid, |y| <= Y; bump masses P(k) = int mu^ h_k^ with a smooth bump h_k (Fourier-truncated). Compare with DG_l(k)
(the discrete Gaussian of Conjecture 7.1 with the gas offset c fitted from the mean). Prediction: |P(k) - DG_l(k)| decreases fast with N."""
import sys,math,numpy as np
exec(open('hexC.py').read().split("lam=.25")[0])
for N in (12,16,20):
    m=N//4; l=.37; Y=2*math.pi*6; ny=721; ys=np.linspace(-Y,Y,ny)
    g=np.array(G(N,m,[l+1j*y for y in ys]))            # log E e^{zS}/E e^{0} relative
    g=g-(l+1j*ys)*N/2                                   # heights from N/2
    g0=np.array(G(N,m,[l+0j]))[0]-l*N/2
    phi=np.exp(g-g0)                                    # char. function of the l-tilted law at y
    mean=np.real(-1j*(phi[ny//2+1]-phi[ny//2-1])/(ys[1]-ys[0])/2)
    # bump masses: h_k = smooth window of width 1 centred at k+c; c = frac part of mean
    c=mean-round(mean); w=lambda y:np.exp(-(y/(Y/3))**2)   # smooth truncation (Gaussian, effectively a smooth bump in x)
    xs=np.arange(-3,4)+c+round(mean)
    Pk=[np.real(np.trapezoid(phi*np.exp(-1j*ys*x)*np.sinc(ys/2/np.pi)*w(ys),ys))/(2*np.pi) for x in xs]
    d=np.arange(-3*N,3*N+1)-N/2; e=l*d-2*math.pi/tau*(d+t)**2; DG=np.exp(e-e.max()); DG/=DG.sum()
    DGk=[DG[np.argmin(abs(d-x+c))] if True else 0 for x in xs]
    print("N",N,"mean %.4f"%mean,"P(k):",np.round(Pk,5),"DG:",np.round(DGk,5),"max diff %.1e"%max(abs(a-b) for a,b in zip(Pk,DGk)),flush=True)
