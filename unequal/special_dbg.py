import sys; sys.argv=['x','.4']
from special import *
from onegas_weight import tab
import mpmath as mp
print("exact law at (22,22,38): negative mass and size of the matrix entries")
for t in (.05,.3,.6):
    X=Hex(Hx(tau,t),(22,22,38))
    for k in (12,17):
        f=(k,k,-2*k); TT,lab=cut2(X,[(tuple(-v for v in f),-1),(f,1)]); Pm=np.fft.fft2(np.array([[cf(TT,lab,(x,y)) for y in xs] for x in xs]))/M**2; d=np.array([TT[i,i] for i in range(len(TT))]); print("  t",t,"k",k,"imag %.0e neg %.0e sum %.6f"%(abs(Pm.imag).max(),-Pm.real[Pm.real<0].sum(),Pm.real.sum()),"diag in [%.3f,%.3f]"%(d.min(),d.max()),"max entry %.1e"%abs(TT).max())
print("scaling at the exact threshold a = N(b*,b*,1), F'(1/3) = 0")
for ta,bs in ((.4,0.5777899),(.3,0.5313806)):
    J.tau=ta; import special as Sp; Sp.tau=ta
    def Fp(b): F,l,D=tab((b,b,1.),ta,2400); return D(F)[400],D(D(D(F)))[400]
    lo,hi=bs-.001,bs+.001; s0=np.sign(Fp(lo)[0])
    for _ in range(40): m=(lo+hi)/2; lo,hi=(m,hi) if np.sign(Fp(m)[0])==s0 else (lo,m)
    F3=Fp(hi)[1]; r=[]
    for N in (20,40,80,160,320):
        W=Sp.Wtab((hi*N,hi*N,1.*N) if False else (hi*N,hi*N,float(N)),sg=.05 if N>100 else .08,n=201); r.append((N,abs(W[1,0])*N**(1/3),W[1,1].real))
    # Airy prediction: W10 = (1/e1)(1/2pi) int exp(-2F(m+iv)) dv, F = F3 N s^3/6 -> (1/e1) (F3 N)^(-1/3) Ai(0)
    e1=abs(P3.eh(np.array([1.+0j]),ta))[0]; print(" tau",ta,"F''' %.1f"%F3,"| W10*N^(1/3):"," ".join("%.5f"%v[1] for v in r),"| Airy: %.5f"%(float(mp.airyai(0))/(e1*abs(F3)**(1/3))),"| W11:"," ".join("%.5f"%v[2] for v in r))
