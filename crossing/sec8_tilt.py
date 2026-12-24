# error matrix of the twisted parametrix when the tilt grows with the size, l = lam*n
# question: same-side entries <= C exp(-(2M - C0|lam|) n)?  cross entries at distance d: exp(C0'|lam| n - c d)?
import numpy as np, sys
src=open('sec8.py').read(); base=src[:src.index("if __name__")].replace("np.exp(l*si)","np.exp(-l*si)"); g={}; exec(base,g); build=g['build']
print("2M=.1733 (T=.5)")
for lam in (0.02,.05,.1,-.05):
    for n in (4,6,8,10,12,14):
        l=lam*n; K0,Kl,P,W,B=build(n,l); E=Kl@P-np.eye(len(W)); w=np.array(list(W)); ax=w[:,0]==n; J=w[ax][:,1]; A=abs(E[ax][:,ax]); up=J>n+.5
        off=abs(E[~ax]).max()
        mixed=np.array([(2*j+1)/2>=n+.5 and (2*j-1)/2<n+.5 for j in J]); cl=~mixed
        ss=max(A[up&cl][:,up].max(),A[~up&cl][:,~up].max())
        D=abs(J[cl][:,None]-J[None,:]); X=np.where(up[cl][:,None]!=up[None,:],A[cl],0)
        cr=' '.join('%.1e'%X[D==k].max() for k in (2,4,6,8,10) if (D==k).any())
        print("lam %5.2f n %2d | rows off the axis %.0e | same side %.2e  rate -log/n %.4f | /|e^l-1|: rate %.4f | cross by distance 2,4,..: %s"%(lam,n,off,ss,-np.log(ss)/n,-np.log(ss/abs(np.expm1(l)))/n,cr),flush=True)
