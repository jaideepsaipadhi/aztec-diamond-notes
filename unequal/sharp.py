"""Sharp entrywise test of the master formula with twist: entries where N|lambda-c| is large for BOTH points (so the side of c_0 costs only e^{-N|lambda-c|}), weights t chosen such that the discrete Gaussian is near a tie (large twist effect).
Fixed beforehand from master.out: relative sign s1=-1, twist (l1,l2) -> (-l2,-l1). Free per entry: the overall sign of A.   usage: T=.. sharp.py N"""
import sys,os; ARG=sys.argv[1:]; sys.argv=['x']; from master import *
import sizetest as Z; from centre7 import rev
N=int(ARG[0]); need=float(ARG[1]) if len(ARG)>1 else 3.; z=np.array([-t+N*S.H,-t-N*S.H]); print("RES N",N,"t",t,"z mod 1",np.round(z%1,3),flush=True)
A_=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A_); m=int(round(1.2*N)); m-=m%3; f1,f2=(-m,m,0),(m,-m,0); LL=[(0.,0.),(1.,0.),(0.,1.),(1.,-1.)]; mp=lambda l:(-l[1]+0.,-l[0]+0.); FL=[mp(l) for l in LL]
lamc=lambda x:x@Z.l0-Z.level(x)
def clean(P,off): x=(P+off)/N; g=N*abs(lamc(x)); return np.where(np.isfinite(g)&(g>need)&(np.linalg.norm(x,axis=1)>.5))[0]
rng=np.random.default_rng(int(ARG[2]) if len(ARG)>2 else 0); iw=clean(X.W,1/3); ib=clean(X.B,-1/3); print("RES admissible whites %d of %d, blacks %d of %d"%(len(iw),len(X.W),len(ib),len(X.B)))
def ok(y,x):
    s=np.linspace(0,1,41)[:,None]; P=y+(x-y)*s
    if np.linalg.norm(P,axis=1).min()<.3 or not np.isfinite(Z.level(P)).all(): return False
    q=P[:,2]; k=np.where(q[:-1]*q[1:]<=0)[0]; return all(abs(P[i,0])<1.0 for i in k)
def route(y):      # way points from the centre to y outside the gas regions
    G=[np.array([r*np.cos(p),r*np.sin(p),0]) for r in (.55,.9,1.2) for p in np.linspace(0,2*np.pi,24,endpoint=False)]; G=[np.array([g_[0],g_[1],-g_[0]-g_[1]]) for g_ in G]; free=lambda u,v:np.isfinite(Z.level(u+(v-u)*np.linspace(0,1,41)[:,None])).all() and np.linalg.norm(u+(v-u)*np.linspace(0,1,41)[:,None],axis=1).min()>.1
    G=[g_ for g_ in G if np.isfinite(Z.level(g_[None])[0])]; near=[g_ for g_ in G if np.linalg.norm(g_)<.9 and free(.12*g_/np.linalg.norm(g_),g_)]
    if np.linalg.norm(y)<.9 and free(.12*y/np.linalg.norm(y),y): return [y]
    for g_ in near:
        if free(g_,y): return [g_,y]
    for g_ in near:
        for h_ in G:
            if free(g_,h_) and free(h_,y): return [g_,h_,y]
    return None
_x,_s=start(np.array([.3,.5,-.8])); _v=np.array([.3,.5,-.8])*.5; _s=track(_s,_x,_v,20); C0_=(_s.I+_v@np.log(np.array([abs(S.h1.E(q_,_s.u)) for q_ in AL]))).real-Z.level(_v[None])[0]
W=[];pairs=[]
for i in rng.permutation(iw):
    y=(X.W[i]+1/3)/N
    if route(y) is None: continue
    c=[j for j in rng.permutation(ib) if .25<np.linalg.norm((X.B[j]-1/3)/N-y) and ok(y,(X.B[j]-1/3)/N)][:4]
    if len(c)>=3: W.append(tuple(int(v) for v in X.W[i])); pairs+=[(tuple(int(v) for v in X.B[j]),len(W)-1) for j in c]
    if len(W)==7: break
sol=[]; 
for l in LL: H=X if l==(0.,0.) else twisted(X,[(f1,-1,l[0]),(f2,1,l[1])]); g=H.solve(W,pairs); sol.append((g,rev(H).solve(W,pairs)))
acc=max(float(np.median(abs(g-h)/abs(g))) for g,h in sol); R=[]
cache={}
def one(n,b,j):
    w=W[j]; y=(np.array(w)+1/3)/N; x=(np.array(b)-1/3)/N; good=max(abs(g[n]-h[n])/abs(g[n]) for g,h in sol)<1e-3
    if not good: return
    if j not in cache:
        rt_=route(y); x0,s0=start(rt_[0])
        for q_ in rt_: s0=track(s0,x0,q_,40); x0=q_
        sy=s0; cache[j]=(sy,contour(sy,y,-1,N,.004))
    sy,B=cache[j]; sx=track(sy,y,x,40); FV=lambda s_,v:(s_.I+v@np.log(np.array([abs(S.h1.E(q_,s_.u)) for q_ in AL]))).real-Z.level(v[None])[0]; dv=(abs(dphi(sy,y)),abs(dphi(sx,x)),abs(FV(sy,y)-C0_),abs(FV(sx,x)-C0_)); lost=max(dv[:2])>1e-6 or max(dv[2:])>.04
    if lost: print('RES  saddle lost',w,b,'dphi %.0e %.0e level %.2f %.2f'%dv); return
    if not all(.02*tau<q_.u.imag<.48*tau for q_ in (sx,sy)): print('RES  not liquid (saddle within .02 tau of an oval)',w,b); return
    A=contour(sx,x,1,N,.004); cr=crossings(A,B); V=value(N,b,w,arr(A),arr(B),z,FL); RR=[(resid(pa,pb,z,FL),sg,JJ.J(b,w,pa.u)) for pa,pb,sg in cr]; E=np.array([V[k]-np.real(sum(sg*rf[k]*jj for rf,sg,jj in RR)) for k in range(4)]); G=np.array([g[n] for g,_ in sol]); E*=np.sign(E@G)
    R.append((E,G)); print("RES  w",w,"b",b,"N|lam-c| %.1f %.1f"%(N*abs(lamc(y[None])[0]),N*abs(lamc(x[None])[0])),"cr",len(cr),"| rel err"," ".join("%.3f"%v for v in abs(E-G)/abs(G)),"| twist effect exact"," ".join("%+.3f"%(G[k]/G[0]-1) for k in (1,2,3)),"formula"," ".join("%+.3f"%(E[k]/E[0]-1) for k in (1,2,3)),flush=True)
for n,(b,j) in enumerate(pairs):
    try: one(n,b,j)
    except ArithmeticError: print('RES  path grazes a boundary',W[j],b)
if R:
    E=np.array([r[0] for r in R]);G=np.array([r[1] for r in R]); q=abs(E-G)/abs(G); te=(G[:,1:]/G[:,:1]-1).ravel(); tf=(E[:,1:]/E[:,:1]-1).ravel(); big=abs(te)>.1
    print("RES SUMMARY N",N,"t",t,"entries",len(R),"| rel error median %.3f max %.3f"%(np.median(q),q.max()),"| twist effects >10%%: %d, median |formula-exact| %.3f, median |exact| %.3f"%(big.sum(),np.median(abs(te-tf)[big]) if big.any() else 0,np.median(abs(te)[big]) if big.any() else 0),"| correlation %.4f"%np.corrcoef(te,tf)[0,1])
