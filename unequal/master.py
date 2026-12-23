"""Direct test of the master formula  E_{A,B} = dbl(A x B) + sum_p eps_p e^{l.n_p} J(p)  with A=A(x) (steepest ascent through c(x)), B=B(y) (steepest descent through c(y)) on the genus 2 curve,
against exact entries of K_l^{-1}. Branches are transported along the segment from y to x (path of the saddle). usage: master.py N ..."""
import sys,os
ARGS=sys.argv[1:]; from centre5 import *
from twist2 import Sl,twisted
from jkernel import JK
from hexdd import Hex
class M(Cs,Sl):
    pass
tau=.4;a=(1.5,1.5,1.);t=float(os.environ.get('T','.1')); S=M(tau,a,t); S.lv=np.zeros(2); g=S.g; t1=g.t1; JJ=JK(tau,t)
_k=np.arange(6); _c=np.array([(-1)**k*2*g.q**((k+.5)**2) for k in _k]); _m=(2*_k+1)*np.pi; _d=_c*_m
def t1(u): return (_c*np.sin(_m*u)).sum()             # scalar versions (fast)
def dt1(u): return (_d*np.cos(_m*u)).sum()
_k4=np.arange(1,7); _c4=2*(-1.)**_k4*g.q**(_k4*_k4)
def t4(u): return 1+(_c4*np.cos(2*np.pi*_k4*u)).sum()
_ref=.31+.07j; _j0=S.J(np.array([_ref]))[0]; _jj=lambda u:t4(u-S.P[1]-S.P[2])*t4(u-S.P[1]+S.P[2])/(t1(u-AL[0])*t1(u-AL[1])*t1(u-AL[2])); _jc=_j0/_jj(_ref)
R2=lambda u:t1(u-S.c0)*t1(u-np.conj(S.c0)); Jf=lambda u:_jc*_jj(u)
_lc=S.lp(_ref)-np.array([dt1(_ref-b)/t1(_ref-b) for b in AL]); LP=lambda u:np.array([dt1(u-b)/t1(u-b) for b in AL])+_lc
class St:      # state on S: u, r=root, ab (abelian map), Io, h
    __slots__=('u','r','ab','I','h')
    def __init__(s,u,r,ab,I,h): s.u,s.r,s.ab,s.I,s.h=u,r,ab,I,h
def rt(u,r): q=np.sqrt(complex(R2(u))); return q if abs(q-r)<abs(q+r) else -q
om=lambda u,r:r*Jf(u); eta=lambda u,r:t1(u-S.f)/r
def h2(u,r): e=eta(u,r)/S.X; return S.gr[0]*(1+e)/2+S.gr[1]*(1-e)/2
def move(s,un):
    d=un-s.u; m=max(1,int(abs(d)/.004)+1)
    for k in range(m):
        d1=d/m; um=s.u+d1/2; r1=rt(um,s.r); u2=s.u+d1; r2=rt(u2,r1); e=(eta(s.u,s.r)+4*eta(um,r1)+eta(u2,r2))/6*d1/S.X; I=(om(s.u,s.r)+4*om(um,r1)+om(u2,r2))/6*d1; q=np.sqrt(complex(h2(u2,r2))); q=q if abs(q-s.h)<abs(q+s.h) else -q; s=St(u2,r2,s.ab+np.array([e,-e])/2+d1/2,s.I+I,q)
    return s
def dphi(s,x): return om(s.u,s.r)+x@LP(s.u)
def newton(s,x):
    u,r=s.u,s.r
    for _ in range(40):
        e=1e-5; f=lambda v:om(v,rt(v,r))+x@LP(v); st=f(u)/((f(u+e)-f(u-e))/(2*e)); st*=min(1,.01/abs(st)); u-=st; r=rt(u,r)
        if abs(st)<1e-13: break
    return move(s,u)
def start(d):
    x=.12*d/np.linalg.norm(d); v=S.sad(x); u=S.c0+v*v; r=(S.sgn*v*S.Rt(np.array([v])))[0]; q=np.sqrt(complex(h2(u,r))); return x,St(u,r,S.ab(v),S.Io_(v),q)
def track(s,x0,x1,n=60):       # adaptive: the saddle may move at most by .1*(distance to c0, ovals) per step, and the root must turn by less than 60 degrees
    a_,h_=0.,1./n
    while a_<1-1e-12:
        h1=min(h_,1-a_); q=newton(s,x0+(x1-x0)*(a_+h1)); d=abs(q.u-s.u); lim=.12*min(abs(((s.u-S.c0).real+.5)%1-.5+1j*(s.u-S.c0).imag),.15)+1e-4
        if d>lim or not 0<q.u.imag<tau/2:
            h_=h1/2
            if h_<2e-4: raise ArithmeticError('track')
            continue
        s=q; a_+=h1; h_=min(h_*1.6,1./n)
    return s
def arm(s,x,sg,dirn,N,step):       # flow from the saddle; sg=+1 ascent of F, -1 descent
    F0=(s.I+x@np.log(np.array([S.h1.E(b,s.u) for b in AL]))).real; P=[s]; e=1e-5; pp=((om(s.u+e,rt(s.u+e,s.r))+x@LP(s.u+e))-(om(s.u-e,rt(s.u-e,s.r))+x@LP(s.u-e)))/(2*e); d=np.exp(-.5j*np.angle(sg*pp))*dirn; s=move(s,s.u+step*d); P.append(s)
    for _ in range(int(4/step)):
        al=min(abs(((s.u-b).real+.5)%1-.5+1j*s.u.imag) for b in AL); st=min(step,.15*al,max(.06*step,.08*abs(((s.u-S.c0).real+.5)%1-.5+1j*(s.u-S.c0).imag)))
        q=sg*np.conj(dphi(s,x)); q/=abs(q); um=s.u+st/2*q; sm=move(s,um); q=sg*np.conj(dphi(sm,x)); q/=abs(q); un=s.u+st*q
        if un.imag<1e-4 or un.imag>tau/2-1e-6 or al<2e-4: break
        s=move(s,un); P.append(s); F=(s.I+x@np.log(abs(np.array([S.h1.E(b,s.u) for b in AL])))).real
        if N*sg*(F-F0)>26: break
    return P
def contour(s,x,sg,N,step): A=arm(s,x,sg,1,N,step); B=arm(s,x,sg,-1,N,step); return B[::-1]+A[1:]
HS=1. if S.h2(np.array([S.f+.21+0j]))[0].real>0 else -1.
def arr(P):      # midpoints and weights, upper part and mirror image
    Q=[move(p,(p.u+q.u)/2) for p,q in zip(P,P[1:])]; du=np.array([q.u-p.u for p,q in zip(P,P[1:])]); u=np.array([q.u for q in Q]); ab=np.array([q.ab for q in Q]).T; I=np.array([q.I for q in Q]); h=np.array([q.h for q in Q]); return np.concatenate([u,u.conj()]),np.concatenate([du,-du.conj()]),np.concatenate([ab,ab.conj()],1),np.concatenate([I,I.conj()]),np.concatenate([h,HS*h.conj()])
def crossings(A,B):
    o=[]
    for i in range(len(A)-1):
        a0,a1=A[i].u,A[i+1].u
        for j in range(len(B)-1):
            b0=B[j].u
            if abs(((a0-b0).real+.5)%1-.5)+abs((a0-b0).imag)>.02: continue
            sh=np.round((a0-b0).real); b0=b0+sh; b1=B[j+1].u+sh; da,db=a1-a0,b1-b0; D=(da.conjugate()*db).imag
            if D==0: continue
            s_=((b0-a0).conjugate()*db).imag/D; r_=((b0-a0).conjugate()*da).imag/D
            if 0<=s_<1 and 0<=r_<1:
                pa,pb=move(A[i],a0+s_*da),move(B[j],b0-sh+r_*db)
                dv=(pb.ab-pa.ab).real
                if np.abs(dv-np.round(dv)).max()<.02 and abs((pb.ab-pa.ab).imag).max()<.02: o.append((pa,pb,np.sign(D)))
    return o
KK=S.k; KW=(-1.)**KK[:,0]
def thetas(D,zz,Ls):       # Th_{S,l}(zz+D) for each l, and Th_odd(D); D shape (2,...)
    sh=D.shape[1:]; v=D.reshape(2,-1); q=S.Q; kz=KK+zz; A1=-.5*np.einsum('ni,ij,nj->n',kz,q,kz); L1=-(kz@q); o=KK+np.array([.5,0]); A2=-.5*np.einsum('ni,ij,nj->n',o,q,o); L2=-(o@q); qd=-.5*(q[0,0]*v[0]**2+2*q[0,1]*v[0]*v[1]+q[1,1]*v[1]**2); n0=np.zeros((len(Ls),v.shape[1]),complex); od=np.zeros(v.shape[1],complex)
    for n in range(len(KK)):
        e=np.exp(A1[n]+L1[n,0]*v[0]+L1[n,1]*v[1]+qd)
        for i,l in enumerate(Ls): n0[i]+=np.exp(KK[n]@np.array(l))*e
        od+=KW[n]*np.exp(A2[n]+L2[n,0]*v[0]+L2[n,1]*v[1]+qd)
    return n0.reshape((len(Ls),)+sh),od.reshape(sh)
def value(N,b,w,A,B,z,Ls):     # A,B from arr(); only zeta in the upper half, times 2 Re
    ua,da,aa,Ia,ha=A; ub,db,ab,Ib,hb=B; m=len(ua)//2; ua,da,aa,Ia,ha=ua[:m],da[:m],aa[:,:m],Ia[:m],ha[:m]; E=lambda u:np.array([S.h1.E(q,u) for q in AL]); d=lambda n:float(np.dot(n,AL)); fb=S.h1.th(-t+ua-d(b))/np.prod(E(ua)**np.array(b,float)[:,None],axis=0)*da; fw=S.h1.th(t+ub+d(w))*np.prod(E(ub)**np.array(w,float)[:,None],axis=0)*db; zz=z-np.round(z)
    D=ab[:,None,:]-aa[:,:,None]; T,od=thetas(D,zz,Ls); T0,_=thetas(np.zeros((2,1),complex),zz,Ls); W=fb[:,None]*fw[None,:]*np.exp(N*(Ib[None,:]-Ia[:,None]))*ha[:,None]*hb[None,:]/od
    return [-2*((T[i]/T0[i,0]*W).sum()).real/(4*np.pi**2) for i in range(len(Ls))]
def resid(pa,pb,z,Ls):
    zz=z-np.round(z); e=1e-4; q=move(pb,pb.u+e); D=(q.ab-pa.ab).reshape(2,1); T,od=thetas(D,zz,Ls); T0,_=thetas(np.zeros((2,1),complex),zz,Ls); return [(T[i,0]/T0[i,0]*pa.h*q.h/od[0])*e for i in range(len(Ls))]
STEP=.01; FL=[(0.,0.),(1.,0.),(0.,1.),(1.,-1.),(-1.,0.),(0.,-1.),(-1.,1.)]
PTS={'w':{'bad1':(.78,-.37,-.41),'bad2':(-.35,.74,-.39),'top':(-.35,-.4,.75)},'b':{'p1':(.45,.25,-.7),'p2':(-.35,-.4,.75),'p3':(.95,-.35,-.6),'p4':(.6,-.62,.02),'p5':(-.2,.6,-.4),'p6':(.2,-.55,.35)}}
if __name__=='__main__':
    REC=[]
    for N in map(int,ARGS):
        A_=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A_); m=int(round(1.2*N)); m-=m%3; f1,f2=(-m,m,0),(m,-m,0); z=np.array([-t+N*S.H,-t-N*S.H]); rd=lambda v,s_:(lambda n:tuple(int(q) for q in (n[0],n[1],s_-n[0]-n[1])))(np.round(N*np.array(v)).astype(int))
        W={k:rd(v,-1) for k,v in PTS['w'].items()}; Bk={k:rd(v,1) for k,v in PTS['b'].items()}; rq=[(b,j) for b in Bk.values() for j in range(len(W))]; LL=[(0.,0.),(1.,0.),(0.,1.),(1.,-1.)]; Gx=[(X if l==(0.,0.) else twisted(X,[(f1,-1,l[0]),(f2,1,l[1])])).solve(list(W.values()),rq).reshape(len(Bk),len(W)) for l in LL]
        for jw,(kw,w) in enumerate(W.items()):
            y=(np.array(w)+1/3)/N; x0,s0=start(y); sy=track(s0,x0,y,30); B=contour(sy,y,-1,N,STEP); aB=arr(B)
            for ib,(kb,b) in enumerate(Bk.items()):
                x=(np.array(b)-1/3)/N; sx=track(sy,y,x,30)
                A=contour(sx,x,1,N,STEP); cr=crossings(A,B); out=[]; V=value(N,b,w,arr(A),aB,z,FL); RR=[(resid(pa,pb,z,FL),sg,JJ.J(b,w,pa.u)) for pa,pb,sg in cr]
                REC.append((N,kw,kb,[(np.round((pb.ab-pa.ab).real).astype(int).tolist()) for pa,pb,_ in cr],V,[[sg*rf[k]*jj for rf,sg,jj in RR] for k in range(len(FL))],[Gx[il][ib,jw] for il in range(4)],abs(dphi(sx,x))))

    # ONE global choice: relative sign s1 of the residue terms, and the identification of the two twists (4 possibilities); per entry only the overall sign (orientation of A) is free
    MAPS={'(l1,l2)':lambda l:(l[0],l[1]),'(-l1,-l2)':lambda l:(-l[0],-l[1]),'(l2,l1)':lambda l:(l[1],l[0]),'(-l2,-l1)':lambda l:(-l[1],-l[0])}; ranks=[]
    def errs(r,mp,s1,part=2):
        o=[]
        for il,l in enumerate(LL):
            k=FL.index(tuple(0.+v for v in mp(l))); tot=(r[4][k] if part!=1 else 0)+s1*(np.real(sum(r[5][k])) if part!=0 else 0); G=r[6][il]; o.append((tot,G))
        sg=np.sign(o[0][0]*o[0][1]); return [abs(sg*v-G)/abs(G) for v,G in o]
    for nm,mp in MAPS.items():
        for s1 in (1,-1): ranks.append((np.median([np.max(errs(r,mp,s1)) for r in REC]),nm,s1))
    ranks.sort(); print("RES global choices (median of max error):",[(round(float(m),4),n,q) for m,n,q in ranks[:4]]); _,nm,s1=ranks[0]; mp=MAPS[nm]
    for r in REC: e=errs(r,mp,s1); G=r[6]; print("RES N",r[0],"w",r[1],"b",r[2],"crossings",r[3],"| rel err l=0,(1,0),(0,1),(1,-1):"," ".join("%.1e"%v for v in e),"| if the twist is ignored:"," ".join("%.1e"%abs(G[0]/G[q]-1) for q in (1,2,3)),"| only integral %.1e only J %.1e"%(max(errs(r,mp,s1,0)),max(errs(r,mp,s1,1))),"" if r[7]<1e-6 else "SADDLE LOST %.0e"%r[7])

