"""(derivative step 1e-4 instead of 1e-3) Explicit kernel near the diagonal: b -> T(s(x_b),s(y_w)) with the type corrector, w fixed (point y), b at distance r. Residual |sum_b K(w',b) T(b)| / max|terms| at whites w' at distance r, times r^2.
Claim: bounded by C(1/r^2+1/N^2...) uniformly in y including the centre y=0 and in N. (Scalar corrector kappa''/(N F'') deliberately NOT used: it would be of relative size N/r^2.)"""
src=open('centre5.py').read().split("if __name__")[0].replace("v,N=p['v'],p['N']; e=1e-3","v,N=p['v'],p['N']; e=1e-4"); assert 'e=1e-4; H=' in src; exec(src)
tau=.4;a=(1.5,1.5,1.);t=.1; S=Cs(tau,a,t); hx=S.h1; I3=np.eye(3,dtype=int); Q=Theta(S,(.13,-.21)); zz=np.array((.13,-.21))
def K(w,b):
    d=np.array(b)-np.array(w); i,j=[k for k in range(3) if d[k]==1]; A,B=(i,j) if (i,j)!=(0,2) else (2,0); return hx.E(AL[A],AL[B])/(hx.th(t+(np.array(w)+I3[A])@AL)*hx.th(t+(np.array(w)+I3[B])@AL))
Y={'0':(0,0,0),'.03':(.02,.01,-.03)}; dirs=[(1,-1,0),(-1,1,0),(0,1,-1),(0,-1,1),(1,0,-1),(-1,0,1),(2,-1,-1),(-2,1,1)]
for N in (640,2560):
    for k,y in Y.items():
        fw=np.round(N*np.array(y)).astype(int); fw[2]=-fw[0]-fw[1]; aw=S.ab(S.sad(fw/N)+1e-9); o=[]
        for r in (2,4,8,16,32):
            if r>N*.3: continue
            m=0;m0=0
            for d in dirs:
                w=fw+r*np.array(d)//(2 if 2 in np.abs(d) and r%2==0 else 1)+np.array([0,-1,0]); A0=[];A1=[];ref=None
                for i,j in ((0,1),(1,2),(2,0)):
                    b=w+I3[i]+I3[j]; p=S.prep(N,b,'b'); ref=p['ph'] if ref is None else ref; p['ph']-=ref.real; l,f0,f1=S.amp(p,lambda q:Q(aw-S.ab(q))); th=Q(aw-p['ab']); A0.append(K(w,b)*l*f0*th); A1.append(K(w,b)*l*(f0+f1)*th)
                M=max(map(abs,A0)); assert np.isfinite(M); m=max(m,abs(sum(A1))/M); m0=max(m0,abs(sum(A0))/M)
            o.append("r=%d: %.2f (%.2f)"%(r,m*r*r,m0*r*r))
        print("RES N",N,"|y|",k,"max over 8 directions of r^2*residual, in brackets without corrector:"," ".join(o),flush=True)
