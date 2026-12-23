"""PRE-REGISTERED. Theorem H for ALL twists. X_N = number of dimers crossing the cut (integer, = -h up to a constant). Claim: sum_x P(X_N=x) q^x = q^{m_N} C(q) T(q;z_N)/T(1;z_N), T(q;z)=sum_k q^{-k} exp(-(2pi/tau)(k+z)^2),
with one Laurent series C(q)=sum c_j q^j, analytic in 0<|q|<oo, the same for all N of BOTH parities, error e^{-kappa N} on every compact set.
Test on |q|=1 (far outside small twist): c_j extracted from N and from N+1. Success: max_j |c_j(N)-c_j(N+1)| falls with N in each case and is < 1e-3 for (8,9) (free: one integer offset per N). Also printed, NOT predicted: signs of c_j. Also TV distance between the law for N and the law rebuilt from C(9)."""
import numpy as np
from hexinv import Hx,region,Kmat
from twist import edges_cut
def law(tau,t,N,n=32):
    h=Hx(tau,t); B,W=region(N); K=Kmat(h,N,B,W); e=edges_cut(W,B); f=[]; s0,l0=np.linalg.slogdet(K); cols=[j for _,j in e]; V=np.linalg.solve(K.T,np.eye(len(B))[cols].T).T     # rows cols of K^-1
    A=np.array([[V[a,i]*K[i2,j2] if False else V[a,i] for (i,_) in e] for a in range(len(e))]); D=np.array([K[i,j] for i,j in e]); G=A*D[None,:]       # G_ab=K^-1(b_a,w_b)K(w_b,b_b)
    q=np.exp(2j*np.pi*np.arange(n)/n); F=np.array([np.linalg.det(np.eye(len(e))+(x-1)*G) for x in q]); p=np.fft.fft(F)/n; return q,F,p.real
def C(tau,t,N,q,F):
    z=-t+N/2; z-=round(z); T=lambda x:sum(x**(-k)*np.exp(-2*np.pi/tau*(k+z)**2) for k in range(-9,10)); return np.fft.fft(F*T(1.)/np.array([T(x) for x in q]))/len(q)
if __name__=='__main__':
    for tau,t in ((.3,.1),(.45,.1),(.45,.3),(.6,.15)):
        cs={}; ps={}
        for N in range(4,11):
            q,F,p=law(tau,t,N); c=C(tau,t,N,q,F).real; s=int(np.argmax(c)); cs[N]=np.roll(c,16-s); ps[N]=np.roll(p,16-s)
        print("tau",tau,"t",t,"max|c(N)-c(N+1)|, N=4..9:",' '.join("%.0e"%abs(cs[N]-cs[N+1]).max() for N in range(4,10)),"| c_j around the top (N=10):",np.array2string(cs[10][12:21],precision=5,suppress_small=True),"| law of X, N=9:",np.array2string(ps[9][13:20],precision=4,suppress_small=True),"N=10:",np.array2string(ps[10][13:20],precision=4,suppress_small=True))
