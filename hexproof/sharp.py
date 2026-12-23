"""Ingredients of the sharp error bound (no condition (C5)).
A: |E(w',w)| for w at a liquid point x, w' on the three rays: max over w' of log|E| - N(c-M-s'X) should stay bounded in N (gauge e^{F}).
   The same for P(b,w') against e^{N(e(s')-c)}, e(s')=-M+s'X. Products then give e^{-2MN}.
B: (C4) at tau=.9,1: pass_i>=max(pass_j,pass_k) if x_j>=0; Z>=c>=H.
C: largest x_k in the gas region, and the largest xbar with min_v(Y+M-xbar W)>0."""
import sys,numpy as np
from levels_liq import Grid,around,cval,p_,q_
from ineq import ser
from c4proof import reach
PP=sorted(v+2*z for v in p_ for z in (-1,0,1)); QQ=sorted(v+2*z for v in q_ for z in (-1,0,1)); rng=np.random.default_rng(3)
def partB(tau):
    G=Grid(tau,nx=240,ny=30); w=np.zeros(3)-9; n=0
    while n<40:
        x=np.sort(rng.uniform(-1,1,3)); x[1]=-x[0]-x[2]
        if not x[0]<x[1]<x[2] or max(abs(x))>.97: continue
        F=G.F(x)
        if x[1]>=0: P=[-reach(G,-F,p_[l]) for l in range(3)]; w[0]=max(w[0],max(P[1],P[2])-P[0])
        c=cval(G.h,x)
        if c is None: continue
        n+=1; w[1]=max(w[1],c-around(G,F,p_[0],PP)); w[2]=max(w[2],-around(G,-F,q_[2],QQ)-c)
    print("RES B tau",tau,"max violations: pass order %.4f, c-Z %.4f, H-c %.4f"%tuple(w),flush=True)
def partC(tau):
    G=Grid(tau,nx=240,ny=30); h=G.h; v=np.linspace(.002,.5,400); YX=[ser(tau,float(y)) for y in v]; Y=np.array([a[0] for a in YX]); X_=np.array([a[1] for a in YX]); M=Y[-1]; W=X_[-1]-X_
    xb=((Y+M)/np.maximum(W,1e-12)).min(); g=0; AL=(1/6,.5,5/6); s_=(-1,1,-1); u=np.linspace(0,2,1201)[:-1]+1j*tau/2
    for a in np.linspace(0,1,41):
        for s in np.linspace(.02,.98,97):
            x=s*((1-a)*np.array((-.5,-.5,1))+a*np.array((-1,0,1))); F=sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u)))+x[k]*np.log(abs(h.E(AL[k],u))) for k in range(3)); d=np.sign(np.roll(F,-1)-F)
            if (d!=np.roll(d,1)).sum()>=6: g=max(g,x[2])
    print("RES C tau",tau,"gas region: max x_k %.3f; xbar %.3f"%(g,xb),flush=True)
def partA(tau,x12):
    from flint import ctx,acb_mat
    from hexinv import Hx,AL
    from hp_hex import HP,approx,kmat
    ctx.prec=260; h=Hx(tau,.1); H=HP(tau,.1); Y,X,_=ser(tau,.5); M,X=Y,-X; x=np.array(x12)/12; c=cval(h,x); o=[]
    for N in (24,36,48):
        w=tuple(int(t*N//12)-(m==2) for m,t in enumerate(x12)); b=(w[0]+1,w[1]+1,w[2]); R=[]
        for ray in range(3):
            for s in (.0,.1,.2,.3,.4,.5):
                m=int(round(s*N))+3; ww=[-m,-m,-m]; ww[ray]=2*m-1
                if max(ww)<=N-1: R.append((tuple(ww),m/N))
        nb=sorted({tuple(v[i]+(i!=q) for i in range(3)) for v,_ in R for q in range(3)}); RW=[v for v,_ in R]; EE=kmat(H,N,nb,RW)*approx(H,N,nb,[w],[(0,0,0)],M=96,rad=.12); PPq=approx(H,N,[b],RW,[(0,0,0)],M=96,rad=.12); L1=lambda z:float(abs(z).mid().log())
        lE=np.array([L1(EE[k,0]) for k in range(len(R))]); lP=np.array([L1(PPq[0,k]) for k in range(len(R))]); sp=np.array([v for _,v in R]); mE=(lE-N*(c-M-sp*X)).max(); mP=(lP-N*(-M+sp*X-c)).max(); pr=lE+lP+2*M*N
        o.append("N=%d: E %+.1f P %+.1f product %+.1f"%(N,mE,mP,max(pr)))
    print("RES A tau",tau,"x*12",x12,"(log of max ratio to the bound)","; ".join(o),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='A':
        tau=float(sys.argv[2]); partA(tau,tuple(map(int,sys.argv[3:6])))
    else:
        for t in (.5,.8,.86,.9,1.): partC(t)
        for t in (.9,1.): partB(t)
