"""Usage: b t R/n n ... ; remainder of log E e^{l d} against the discrete Gaussian -(pi/b)(k+t)^2, d=k+t-s(t), k in Z (n=1,2 mod 4) or Z+1/2 (n=0,3), at l=(2 pi/b) d*, d*/n = +-.01, .02, .03."""
from aztec_macro import *
b,t,rr=map(float,sys.argv[1:4]); D=(-.04,-.03,-.02,-.01,.01,.02,.03,.04); c=t-sfun(t,b)
def dg(n,l,tt,q=1): k=np.arange(-60,61)+(0 if n%4 in (1,2) else .5); e=-q*math.pi/b*(k+tt)**2; w0=np.exp(e-e.max()); mu=(k*w0).sum()/w0.sum(); f=l*k+e; return f.max()+math.log(np.exp(f-f.max()).sum())-e.max()-math.log(w0.sum()),mu
for n in map(int,sys.argv[4:]):
    R=int(round(rr*n)); u=run(n,0,b,R,[],uniform=True)[0]; L=[2*math.pi/b*v*n for v in D]; m,G,s=run(n,t,b,R,L); r=[g-l*u-dg(n,l,t)[0]-l*c for g,l in zip(G,L)]
    print("RES b",b,"t",t,"n",n,"R",R,"| mean error %.1e (shift+.001: %.1e, scale*1.001: %.1e, s=0: %.1e)"%(m-u-c-dg(n,0,t)[1],m-u-c-dg(n,0,t+.001)[1],m-u-c-dg(n,0,t,1.001)[1],m-u-t-dg(n,0,t)[1]),"| d*/n: remainder"," ".join("%g: %.4f"%z for z in zip(D,r)),"| positive",s,flush=True)
