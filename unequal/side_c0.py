"""Prop. 2 of THEOREM_BB.md, tested exactly (no finite-size error): E_{A,B}(b,w) for fixed b,w and DIFFERENT contours A(x'), B(y') (steepest paths of shifted points x',y'), with twist.
Claim: E is the same as long as no crossing leaves through an oval, whatever the crossings are; if the change goes through the inner oval it is a multiple of J_V.
Also K E = (sum eps e^{l n}) delta: row sums for fixed contours.  s1=-1 as found by master.py."""
import sys; ARG=sys.argv[1:]; sys.argv=['x']; from master import *
import master as MM
N=int(ARG[0]); STEP=float(ARG[1]); z=np.array([-t+N*S.H,-t-N*S.H]); Ls=[(0.,0.),(1.,-1.),(.7,.4)]
def ev(b,w,A,B,aA,aB,cr,RR): V=value(N,b,w,aA,aB,z,Ls); return np.array([V[k]-sum(sg*rf[k]*JJ.J(b,w,pa.u) for rf,sg,pa in RR).real if RR else V[k] for k in range(len(Ls))]),np.array(V)
pairs=[((.6,-.35,-.25),(.35,-.05,-.3)),((.78,-.37,-.41),(.6,-.3,-.3)),((-.35,-.4,.75),(-.2,-.55,.75)),((-.3,.7,-.4),(.1,.5,-.6))]
def poly(P): u=np.array([p.u for p in P]); return u
def G(w,ref): return np.where(abs(w)<1e-300,0,w*np.log(np.where(abs(w)<1e-300,1,w/ref)))
def rect(w0,da,db):    # int int d zeta d eta/(eta-zeta), eta-zeta=w0-s da+r db, 0<=s,r<=1; if 0 is inside split there
    D=(da.conjugate()*db).imag; 
    if abs(D)<1e-9*abs(da*db): return da*db/(w0-da/2+db/2)
    s_=(w0.conjugate()*db).imag/((da.conjugate()*db).imag); r_=(w0.conjugate()*da).imag/((da.conjugate()*db).imag)      # w0 = s da - r db
    S_=[0,s_,1] if 0<s_<1 and 0<r_<1 else [0,1]; Rr=[0,r_,1] if len(S_)==3 else [0,1]; o=0
    for a0,a1 in zip(S_,S_[1:]):
        for b0,b1 in zip(Rr,Rr[1:]):
            f=lambda p,q:w0-p*da+q*db; ref=f((a0+a1)/2,(b0+b1)/2); W=[f(a1,b1),f(a0,b1),f(a1,b0),f(a0,b0)]
            if len(S_)==3: W=[0j if abs(v)<1e-14 else v for v in W]
            o+=-sum(sg*complex(G(np.array(v),ref)) for sg,v in zip((1,-1,-1,1),W))*(-1)*(-1)
    return o
def corr(b,w,A,B,near=.06):   # replace midpoint value of the singular part by the exact integral for close segment pairs (same sheet)
    QA=[move(p,(p.u+q.u)/2) for p,q in zip(A,A[1:])]; QB=[move(p,(p.u+q.u)/2) for p,q in zip(B,B[1:])]; ua=np.array([q.u for q in QA]); ub=np.array([q.u for q in QB]); d_=ub[None]-ua[:,None]; sh=np.round(d_.real); o=np.zeros(len(Ls)); zz=z-np.round(z); L=lambda u:np.array([S.h1.E(q,u) for q in AL]); dd=lambda n:float(np.dot(n,AL)); T0,_=thetas(np.zeros((2,1),complex),zz,Ls)
    for i,j in np.argwhere(abs(d_-sh)<near):
        p,q=QA[i],QB[j]; D=q.ab-p.ab
        if np.abs((D-np.round(D.real))-(q.u-p.u-sh[i,j])*np.array([1,1])*0).max()>.35: continue
        if abs(q.r-p.r)>abs(q.r+p.r) and np.abs(D.real-np.round(D.real)).max()>.2: continue
        T,od=thetas(D.reshape(2,1),zz,Ls); wm=q.u-p.u-sh[i,j]; F=np.array([T[k,0]/T0[k,0] for k in range(len(Ls))])*p.h*q.h/od[0]*wm*(S.h1.th(-t+p.u-dd(b))/np.prod(L(p.u)**np.array(b,float))*S.h1.th(t+q.u+dd(w))*np.prod(L(q.u)**np.array(w,float))*np.exp(N*(q.I-p.I)))
        da,db=A[i+1].u-A[i].u,B[j+1].u-B[j].u; w0=B[j].u-A[i].u-sh[i,j]; ex=rect(w0,da,db); o+=(-2*(F*(ex-da*db/wm)).real/(4*np.pi**2))
    return o
def resid2(pa,pb):
    n=np.round((pb.ab-pa.ab).real); e=1e-4; q=move(pa,pa.u+e); q2=move(pa,pa.u-e); zz=z-np.round(z); T0,_=thetas(np.zeros((2,1),complex),zz,Ls); sg=1 if abs(pb.h-pa.h)<abs(pb.h+pa.h) else -1; o=0
    for v,ee in ((q,e),(q2,-e)): T,od=thetas((v.ab-pa.ab+n).reshape(2,1),zz,Ls); o=o+np.array([T[k,0]/T0[k,0] for k in range(len(Ls))])*pa.h*v.h*sg/od[0]*ee/2
    return o
rd=lambda v,s_:(lambda n:tuple(int(q) for q in (n[0],n[1],s_-n[0]-n[1])))(np.round(N*np.array(v)).astype(int))
if len(ARG)>2: pairs=pairs[int(ARG[2]):int(ARG[3])]
def sig(P):     # passages of the line Re u = Re c0: above (a) or below (b) c0, and the smallest distance to c0
    o='';m=9
    for p,q in zip(P,P[1:]):
        r0,r1=((p.u-S.c0).real+.5)%1-.5,((q.u-S.c0).real+.5)%1-.5; m=min(m,abs(r0+1j*(p.u-S.c0).imag))
        if r0*r1<0 and abs(r0-r1)<.5: o+='a' if (p.u.imag+q.u.imag)/2>S.c0.imag else 'b'
    return ''.join(sorted(o)) or '-',round(m,4)
for yv,xv in pairs:
    w=rd(yv,-1); b=rd(xv,1); y=(np.array(w)+1/3)/N; x=(np.array(b)-1/3)/N; x0,s0=start(y); sy=track(s0,x0,y,30); base=None; out=[]; print('RES pair',w,b)
    for dx in ((0,0,0),(.12,-.06,-.06),(-.1,.12,-.02),(.05,.1,-.15),(-.15,-.05,.2)):
        yy=y+.6*np.array(dx)[[1,2,0]]; xx=x+np.array(dx); s1=track(sy,y,yy,10); B=contour(s1,yy,-1,N,STEP); sx=track(sy,y,xx,24); A=contour(sx,xx,1,N,STEP); cr=crossings(A,B); print('RES    dx',dx,'A passes c0:',sig(A),'B:',sig(B)); continue
        aA,aB=arr(A),arr(B); RR=[(resid2(pa,pb),sg,pa) for pa,pb,sg in cr]; E,V=ev(b,w,A,B,aA,aB,cr,RR); C_=corr(b,w,A,B); E=E+C_; V=V+C_
        if base is None: base=(E,A,B,aA,aB,cr,RR); ref=E
        sgn=np.sign((E*ref).sum()); I=[float(np.real(-sum(sg*rf[k] for rf,sg,_ in RR))) if RR else 0. for k in range(3)]; out.append((sgn*E,sgn*V,len(cr),[round(v,3) for v in I]))
