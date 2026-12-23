"""PRE-REGISTERED. Several black dents on n_1=N and white dents on n_2=-N, at distances d (units of the side) from the common corner; near and crossing pairs mixed.
Rule (Theorem K): r_ij = min_{s_w<u<s_b}(F_w-F_b)(u) - (F_w(s_w)-F_b(s_b)) >= 0 for near pairs (s_w<s_b). Take the partial matching of near pairs with maximal sum r; matched dents drop out; the others shift the bubble by sum(s_w-s_b)/2.
Entry formula: K_l^-1(b,w) ~ I_l (double integral over the loops through s_b, s_w, one fixed lift) + G (single integral, only if s_w<s_b).
Part A (exact solves, N=6,8,10): |log misfit| of det(entry formula) falls from N=6 to 10 and is < 2e-2 at N=10.
Part B (entry formula, N=64,128,256,512): with the predicted shift the leading-order misfit at N=512 is < .03 and falls from 64 to 512; every alternative partial matching whose limit differs by more than .1 misses by more than .05.
All mod l; no free parameter. tau=.45, l=.8."""
import numpy as np,itertools
from concurrent.futures import ProcessPoolExecutor
from regimes import V
from hexinv import AL
l=.8; tau=.45; md=lambda g:g-l*round(g/l)
LAY={"L1":((.5,.75),(.5,.75)),"L2":((.2,.6),(.2,.6)),"L3":((.2,.3),(.25,.6)),"L4":((.15,.3,.7),(.2,.5,.6)),"L5":((.15,.3),(.15,.3))}
class E(V):
    def entry(s,ll):
        h=s.h; d=lambda n:float(np.dot(n,AL)); Z,Y=s.sb+s.iv,s.sw+s.iv; s.a0=-s.lg(np.array([s.sb+0j]),s.b).real[0]; s.c0=s.lg(np.array([s.sw+0j]),s.w).real[0]
        fz=-np.exp(-s.lg(Z,s.b)-s.a0)*h.th(-h.t+Z-d(s.b))*s.dw; fy=np.exp(s.lg(Y,s.w)-s.c0)*h.th(h.t+Y+d(s.w))*s.dw
        D=fz@(h.Th(s.z+(Y[None,:]-Z[:,None])/2,ll)/h.Th(s.z,ll)/h.Eh(Z[:,None],Y[None,:]))@fy; G=0
        if s.sw<s.sb:
            x=np.linspace(s.sw,s.sb,4001)[1:-1]; g=(s.lg(x+0j,s.w)-s.lg(x+0j,s.b)).real; s.r=(g.min()-s.a0-s.c0)/s.N
            for x0,sg in ((2/3,1),(x[g.argmin()],-1)): u=x0+s.iv; G+=sg*(np.exp(-s.lg(u,s.b)+s.lg(u,s.w)-s.a0-s.c0)*h.th(-h.t+u-d(s.b))*h.th(h.t+u+d(s.w))).sum()*s.dw
        else: s.r=None
        return D+G
def build(t,N,lay,M=500):
    bs,ws=LAY[lay]; e=[[E(tau,t,N,x,y,M) for y in ws] for x in bs]; A={ll:np.array([[v.entry(ll) for v in r] for r in e]) for ll in (0.,-l)}
    g=np.log(abs(np.linalg.det(A[-l])/np.linalg.det(A[0.]))); r=[[v.r for v in q] for q in e]; k=len(bs); z=e[0][0].z; Th=e[0][0].h.Th; opts=[]
    for m in range(k+1):
        for S in itertools.combinations(range(k),m):
            for T in itertools.permutations(range(k),m):
                if all(r[i][j] is not None for i,j in zip(S,T)):
                    sh=(sum(e[0][j].sw for j in range(k) if j not in T)-sum(e[i][0].sb for i in range(k) if i not in S))/2; f=float(np.log(Th(z+sh,-l)/Th(z+sh,0.)*Th(z,0.)/Th(z,-l))); opts.append((sum(r[i][j] for i,j in zip(S,T)),list(zip(S,T)),sh,f))
    opts.sort(key=lambda o:-o[0]); return g,opts,e
def exact(a):
    from hp_hex import HP,kmat,region,ctx,arb,acb_mat
    from twist import edges_cut
    t,N=a; ctx.prec=420; h=HP(tau,t); B,W=region(N); K=kmat(h,N,B,W); Kl=acb_mat(K); f=arb(l).exp(); o={}
    for i,j in edges_cut(W,B): Kl[i,j]=Kl[i,j]*f
    for q,(bd,wd) in LAY.items():
        r=lambda x:int(round(x*N)); bs=[(N,-N+r(x)+1,-r(x)) for x in bd]; ws=[(N-1-r(y),-N,r(y)) for y in wd]
        if len(set(bs))<len(bs) or len(set(ws))<len(ws): o[q]=None; continue
        ib=[B.index(b) for b in bs]; k=len(bs); R=acb_mat([[int(W[a]==w) for w in ws] for a in range(len(W))]); X=[M.solve(R) for M in (K,Kl)]; dd=[acb_mat([[x[i,c] for c in range(k)] for i in ib]).det() for x in X]; o[q]=float(abs((dd[1]/dd[0]).real))
    return o
if __name__=='__main__':
    print("Part A"); J=[(t,N) for N in (10,8,6) for t in (.1,.3)]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(exact,J)))
    for t in (.1,.3):
        for q in LAY:
            print("  t",t,q,' '.join("N=%d: R %.5f misfit %+.1e;"%(N,R[t,N][q],md(np.log(R[t,N][q])-build(t,N,q)[0])) if R[t,N][q] else "N=%d: dents coincide;"%N for N in (6,8,10)),flush=True)
    print("Part B")
    for t in (.1,.3):
        for q in LAY:
            b=[build(t,N,q) for N in (64,128,256,512)]; g,op,_=b[-1]; print("  t",t,q,"matching",op[0][1],"shift %.3f"%op[0][2],"| misfit",' '.join("%+.4f"%md(x[0]-x[1][0][3]) for x in b),"| alternatives (matching, shift, limit difference, misfit):",' '.join("%s %.2f %.3f %+.3f;"%(o[1],o[2],abs(md(o[3]-op[0][3])),md(g-o[3])) for o in op[1:]),flush=True)
