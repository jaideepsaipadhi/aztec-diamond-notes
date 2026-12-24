# REGISTERED 09:50: numerical check of the odd-side residual: N 28, m 5 with a 1.5x longer y-range (Y = 18 pi) and the same dy. If the 6.8e-6 moves, it is Fourier truncation, not parity.
# OLD 09:20 (N = 40 too slow, killed): N = 24 (sides 24,22,22 even) and N = 28 (28,25,25 odd). Parity hypothesis: even small-bump error <= 3e-6, odd ~ 1e-5.
"""REGISTERED 09:00 (redesign of the 03:10 test): t = .4 so that the law has two visible bumps (ratio ~ e^{-2.5} at tau .5); P(k) and DG(k) aligned by the best integer shift (the window offset is an integer plus the gas offset). Prediction: max |P - DG| decreases fast with N.
OLD: direct test of the pointwise law. mu = law of S_F (window m = N/4, regular hexagon tau .5, t .1, tilt l = .37) from exact
E e^{(l+iy)S_F} on a y-grid, |y| <= Y; bump masses P(k) = int mu^ h_k^ with a smooth bump h_k (Fourier-truncated). Compare with DG_l(k)
(the discrete Gaussian of Conjecture 7.1 with the gas offset c fitted from the mean). Prediction: |P(k) - DG_l(k)| decreases fast with N."""
import sys,math,numpy as np
exec(open('hexC.py').read().split("lam=.25")[0].replace('X=Hex(Hx(tau,t),(Nhex,)*3)','X=Hex(Hx(tau,t),(Nhex,int(round(.9*Nhex)),int(round(.9*Nhex))))').replace("'0.5','0.1','0.1'","'0.5','0.4','0.1'"))
for N,m_ in ((28,5),):
    m=m_; l=.37; Y=2*math.pi*9; ny=1081; ys=np.linspace(-Y,Y,ny)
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
    Pk=np.array(Pk); best=None
    for sh in range(-len(DG),len(DG)):
        cand=np.array([DG[i+sh] if 0<=i+sh<len(DG) else 0 for i in range(len(xs))])
        err=abs(cand-Pk).max()
        if best is None or err<best[0]: best=(err,cand)
    DGk=best[1]
    print("N",N,"mean %.4f"%mean,"P(k):",np.round(Pk[2:5],7),"DG:",np.round(DGk[2:5],7),"max diff %.1e"%max(abs(a-b) for a,b in zip(Pk,DGk)),flush=True)
