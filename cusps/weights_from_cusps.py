"""Theorem O: from the cusp apices, the spectral curve and a, rebuild ALL edge weights (alpha_i, beta_i) up to one common factor (a gauge). x=1/z, hatPhi(x)=(1-x)^3 Phi.
hatPhi_21 = C(1-z_1 x)(1-z_2 x), hatPhi_22 = 1+c_1 x+c_2 x^2+x^3 with hatPhi_22(1/z_i)=w_i(1-1/z_i)^3, hatPhi_11 = trace - hatPhi_22, hatPhi_12 from det=(1-x)^6; then peel factors: at x=1 the product is rank one with column (1,first parameter)."""
import warnings,numpy as np; warnings.filterwarnings('ignore')
from numpy.polynomial import polynomial as P
from endtoend import run,Phi
def rebuild(al,be):
    o=run(al,be); a,Ps,rec,tc,tr_,ov=o; xs=np.linspace(-1,-.1,4); T=np.polynomial.polynomial.polyfit(xs,[((1-x)**3*np.trace(Phi(np.array(1/x),al,be))).real for x in xs],3)      # the curve
    pts=[]
    for i in (0,1):
        z,sh=rec[i][0]; t=P.polyval(1/z,T)/(1-1/z)**3; R=np.sqrt(t*t-4); pts.append((z,(t+np.sign(t)*sh*R)/2))
    X=np.array([1/z for z,_ in pts]); rhs=np.array([w*(1-1/z)**3 for z,w in pts])-1-X**3; c1,c2=np.linalg.solve(np.stack([X,X*X],1),rhs)
    m22=np.array([1,c1,c2,1.]); m21=P.polymul([1,-pts[0][0]],[1,-pts[1][0]]); m11=P.polysub(T,m22); det=P.polypow([1,-1],6); q,r=P.polydiv(P.polysub(P.polymul(m11,m22),det),m21); res=abs(r).max(); M=[[m11,q],[m21,m22]]; par=[]
    for k in range(6):
        c=P.polyval(1.,M[1][0])/P.polyval(1.,M[0][0]); par.append(c); A=[[np.array([1.]),np.array([0,-1/c])],[np.array([-c]),np.array([1.])]]
        N=[[P.polyadd(P.polymul(A[i][0],M[0][j]),P.polymul(A[i][1],M[1][j])) for j in (0,1)] for i in (0,1)]; D=[[P.polydiv(N[i][j],[1,-1]) for j in (0,1)] for i in (0,1)]; res=max(res,max(abs(D[i][j][1]).max() for i in (0,1) for j in (0,1))); M=[[D[i][j][0] for j in (0,1)] for i in (0,1)]
    par=np.array(par); return par/par[0],np.ravel(np.stack([al,be],1))/al[0],res
if __name__=='__main__':
    rng=np.random.default_rng(11); W=[]
    for _ in range(12):
        al=np.exp(rng.normal(0,.7,3)); be=np.exp(rng.normal(0,.7,3)); be*=(al.prod()/be.prod())**(1/3)
        try: p,t,res=rebuild(al,be)
        except Exception as e: print("skipped",type(e).__name__,e); continue
        W.append(abs(p/t-1).max()); print("true a1,b1,a2,b2,a3,b3 (a1=1):",np.round(t,4),"rebuilt:",np.round(p,4),"max rel. error %.0e"%W[-1])
    print("cases",len(W),"worst %.1e"%max(W))
