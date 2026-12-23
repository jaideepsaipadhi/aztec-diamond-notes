"""PRE-REGISTERED (second). mixed_blind.py missed its criteria: Part A in 2 of 10 cases (entry formula drops two loops that are not yet negligible at N<=10), Part B in L1,t=.1 (.10 at N=512, halving); and it hardly separated the alternatives.
Here tau=.6, l=.8, t chosen per layout (before the run, by the rule itself) so that the predicted bubble is near a tie and the alternative matchings give different limits.
Part A: exact solves against det of the full formula P_l (all loops, common lifts), N=8,10: |log misfit| < .05 at N=10 whenever cond = |det|/prod-permanent of P_0 > .01 ; smaller cond listed, not counted.
Part B: entry formula, N=128,256,512,1024. Success for a layout: |misfit| of the rule falls from 256 to 1024, and at N=1024 it is < 1/3 of the misfit of every alternative whose limit differs from the rule's by > .05."""
import numpy as np,itertools,sys
from concurrent.futures import ProcessPoolExecutor
import mixed_blind as mb
from mixed_blind import LAY,md,l
mb.tau=.6; TT={}
def tchoice(q):     # maximise the smallest limit difference to alternatives with different shift, on a grid, at N=1024 positions
    best=(-1,)
    _,op,e=mb.build(.1,1024,q,40); Th=e[0][0].h.Th; k=len(op); f=lambda z,s:float(np.log(Th(z+s,-l)/Th(z+s,0.)))
    for t in np.arange(-.48,.5,.02):
        z=-t; d=[abs(md(f(z,o[2])-f(z,op[0][2]))) for o in op[1:] if abs(o[2]-op[0][2])>1e-3] or [abs(md(f(z,op[0][2])-f(z,0.)))]; m=min(d)
        if m>best[0]: best=(m,round(float(t),2))
    return best
def full(a):
    from hp_hex import HP,kmat,region,ctx,arb,acb_mat,approx
    from twist import edges_cut
    from pairs_blind2 import lift
    q,t,N=a; ctx.prec=420; h=HP(.6,t); B,W=region(N); K=kmat(h,N,B,W); Kl=acb_mat(K); f=arb(l).exp()
    for i,j in edges_cut(W,B): Kl[i,j]=Kl[i,j]*f
    bd,wd=LAY[q]; r=lambda x:int(round(x*N)); bs=[(N,-N+r(x)+1,-r(x)) for x in bd]; ws=[(N-1-r(y),-N,r(y)) for y in wd]; k=len(bs)
    if len(set(bs))<k or len(set(ws))<k: return None
    ib=[B.index(b) for b in bs]; R=acb_mat([[int(W[a]==w) for w in ws] for a in range(len(W))]); X=[M.solve(R) for M in (K,Kl)]; dd=[acb_mat([[x[i,c] for c in range(k)] for i in ib]).det() for x in X]; ex=float((dd[1]/dd[0]).real)
    P0=approx(h,N,bs,ws,[(0,0,0)],0); P1=approx(h,N,bs,ws,[(0,0,0)],-l); P1=acb_mat([[P1[i,j]*(arb(-l)*lift(bs[i],ws[j])).exp() for j in range(k)] for i in range(k)]); p=float((P1.det()/P0.det()).real); per=sum(np.prod([abs(float(P0[i,s[i]].real)) for i in range(k)]) for s in itertools.permutations(range(k)))
    return ex,md(np.log(ex/p)) if ex/p>0 else 9.,abs(float(P0.det().real))/per
if __name__=='__main__':
    T={q:tchoice(q) for q in LAY}; print("t choices (min limit difference, t):",T,flush=True)
    if len(sys.argv)>1: sys.exit()
    print("Part B")
    for q in LAY:
        t=T[q][1]; b=[mb.build(t,N,q,700) for N in (128,256,512,1024)]; g,op,_=b[-1]; print("  ",q,"t",t,"matching",op[0][1],"shift %.3f"%op[0][2],"| misfit",' '.join("%+.4f"%md(x[0]-x[1][0][3]) for x in b),"| no change of law %+.3f"%md(g),"| alternatives (matching, shift, limit difference, misfit):",' '.join("%s %.2f %.3f %+.3f;"%(o[1],o[2],abs(md(o[3]-op[0][3])),md(g-o[3])) for o in op[1:]),flush=True)
    print("Part A"); J=[(q,T[q][1],N) for N in (10,8) for q in LAY]
    with ProcessPoolExecutor(2) as ex: R=dict(zip(J,ex.map(full,J)))
    for q in LAY: print("  ",q,' '.join(("N=%d: R %.4f misfit %+.1e cond %.3f;"%(N,*R[q,T[q][1],N])) if R[q,T[q][1],N] else "N=%d: dents coincide;"%N for N in (8,10)),flush=True)
