"""facet2.py with 400-bit solves (weights are the double-precision numbers, taken as exact). Expectation stated before the run: if the miss is slow convergence, facet-2 error decreases with rate about the gap (.144 per n, factor .32 per 8 steps)."""
import sys,numpy as np,time
sys.path.insert(0,'../crossing')
from concurrent.futures import ProcessPoolExecutor
from flint import arb,arb_mat,ctx
from genus2 import Kf
from fock import K
from delta_genus2 import f,m,A,md
pts=[(.2,.45),(.57,.76)]
def job(n):
    ctx.prec=400; M,W,B=K(Kf(f),n); C=M.tocoo(); N=M.shape[0]; z=-f.t+n*(f.Aab[2]-f.Aab[1]); faces=[(int(round(2*n*b[0]))//2*2,int(round(2*n*b[1]))//2*2+1) for b in pts]
    mid=2*(n//4)+1; iw=2*(n//4); cb=[B[1,mid],B[2*n-1,mid]]; cw=[W[iw,2],W[iw,2*n]]; Mt=arb_mat(N,N); Mm=arb_mat(N,N); R=arb_mat(N,2); S=arb_mat(N,2)
    for k,b,v in zip(C.row,C.col,C.data): Mm[int(k),int(b)]=arb(float(v)); Mt[int(b),int(k)]=arb(float(v))
    for q in (0,1): R[cw[q],q]=1; S[cb[q],q]=1
    col=Mm.solve(R,algorithm='approx'); row=Mt.solve(S,algorithm='approx'); Wi={k:v for v,k in W.items()}; Bi={k:v for v,k in B.items()}; out=[]
    for i,(i0,j0) in enumerate(faces):
        e=0; d=[]
        for x,X in enumerate('LR'):
            for y,Y in enumerate('DU'):
                s=arb(0)
                for k,b,v in zip(C.row,C.col,C.data):
                    k,b=int(k),int(b)
                    if min(Wi[k][0],Bi[b][0])==i0 and (Wi[k][1]+Bi[b][1])/2<j0: s=s-(1 if Bi[b][0]>Wi[k][0] else -1)*row[k,x]*arb(float(v))*col[b,y]
                D=float((s/col[cb[x],y]).mid()); p=-(m(z-(A[X]-A[Y]))-m(z))[i]; d.append((round(D,4),round(p,4))); e=max(e,abs(md(D-p)))
        out.append((e,d))
    return n,out
if __name__=='__main__':
    t=time.time()
    with ProcessPoolExecutor(2) as ex:
        for n,o in ex.map(job,(12,20,16,28,24,32)): print("n",n,"error facet 1 %.1e, facet 2 %.1e"%(o[0][0],o[1][0]),"| facet 2 (Delta, prediction)",[(float(a),float(b)) for a,b in o[1][1]],"%.0fs"%(time.time()-t),flush=True)
