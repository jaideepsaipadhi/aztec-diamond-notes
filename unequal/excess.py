"""How big would an uncancelled bad term (e^l-1) e^{N nu(x,y)} be in the size test?  excess(y)=max over liquid x of nu(x,y)-(c(y)-c(x)), nu=-max_O sum (x-y).l.  Compare log2 of sup ratio with N*excess.
Also the solver check: residual of the twisted solve through a second solve with reversed ordering (rel. difference, median and max over entries that matter)."""
from sizetest import *
from centre7 import rev
Lo=V.l[:,-1,:]; g_=np.stack(np.meshgrid(np.linspace(-1.5,1.5,121),np.linspace(-1.5,1.5,121),indexing='ij'),-1).reshape(-1,2); XX=np.column_stack([g_,-g_.sum(1)]); XX=XX[abs(XX[:,2])<1]; lv=level(XX); ok=np.isfinite(lv); XX,lv=XX[ok],lv[ok]; ex={}
for k,y in Y.items():
    if k=='centre': continue
    ly=level(y[None])[0]; e=-((XX-y)@Lo).max(1)-(ly-lv); i=e.argmax(); ex[k]=(round(float(e[i]),3),np.round(XX[i],2).tolist())
print("RES excess:",ex)
for N in (18,24,30):
    A=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A); m=int(round(1.2*N)); m-=m%3; f1,f2=(-m,m,0),(m,-m,0); Bx=(X.B-1/3)/N; lev=level(Bx); ok=np.where(np.isfinite(lev))[0]; bs=[tuple(int(q) for q in X.B[i]) for i in ok]; W=[];nm=[k for k in Y if k!='centre']
    for k in nm: n=np.round(N*Y[k]).astype(int); n[2]=-n[0]-n[1]; W.append(tuple(int(q) for q in n+np.array([0,-1,0])))
    WW=(np.array(W)+1/3)/N; ly=level(WW); rq=[(b,j) for j in range(len(W)) for b in bs]; o=[]
    G0=X.solve(W,rq).reshape(len(W),-1); G0r=rev(X).solve(W,rq).reshape(len(W),-1)
    H=twisted(X,[(f1,-1,1.),(f2,1,-1.)]); G=H.solve(W,rq).reshape(len(W),-1); Gr=rev(H).solve(W,rq).reshape(len(W),-1)
    for j,k in enumerate(nm):
        w=np.exp(-N*(ly[j]-lev[ok])); nu=np.exp(-N*((Bx[ok]-WW[j])@Lo).max(1)); good=(abs(G-Gr)[j]*w<.05)&(abs(G0-G0r)[j]*w<.05); s1,s0=(abs(G[j])*w)[good].max(),(abs(G0[j])*w)[good].max(); o.append("%s: usable %.2f sup l=0 %.2f, twisted %.2f, a bad term would give %.1f"%(k,good.mean(),s0,s1,((np.e-1)*nu*w)[good].max()))
    print("RES N",N," | ".join(o),flush=True)
