"""Larger n for liquid.py (same formula). Reports pointwise errors and the mean signed error over a (2r+1)x(2r+1) block of neighbouring faces of the same parity class (the O(n^{-1/2}) term oscillates, so block means should fall faster)."""
import sys,subprocess,numpy as np
from concurrent.futures import ThreadPoolExecutor
import liquid as Q
from liquid import K,G1,G2,md,crit,pred,zn,XY,PT
def table(g,n,prec):
    M,W,B=K(g.model(),n); C=M.tocoo(); wo=sorted(W); bo=sorted(B); wi={W[w]:r for r,w in enumerate(wo)}; bi={B[b]:r for r,b in enumerate(bo)}; Wi={k:v for v,k in W.items()}; Bi={k:v for v,k in B.items()}; mid=2*(n//4)+1; iw=2*(n//4)
    rows=[wi[k] for k in C.row]; cols=[bi[k] for k in C.col]; s="%d %d\n"%(M.shape[0],len(rows))+"\n".join("%d %d %.17g"%t for t in zip(rows,cols,C.data))+"\n%d %d %d %d\n"%(wi[W[iw,2]],wi[W[iw,2*n]],bi[B[1,mid]],bi[B[2*n-1,mid]])
    o=subprocess.run(['/tmp/band',str(prec)],input=s,capture_output=True,text=True).stdout.strip().split("\n"); P=np.array([list(map(float,l.split())) for l in o[:-1]]); inc=np.zeros((2*n,2*n+3,4))
    for k,b,p in zip(C.row,C.col,P): w0,b0=Wi[k],Bi[b]; inc[min(w0[0],b0[0]),(w0[1]+b0[1])//2]-= (1 if b0[0]>w0[0] else -1)*p      # edge crosses height (j+j')/2 = integer+1/2 -> floor
    return np.cumsum(inc,1),float(o[-1])     # H[i0,J] = sum over edges with centre height < J+1
def errs(g,n,H,pt,r=0):
    z=zn(g,n); i0=int(round(2*n*pt[0]))//2*2; j0=int(round(2*n*pt[1]))//2*2+1; E=[]; q0=crit(g,*pt)
    for a in range(-r,r+1):
        for b in range(-r,r+1):
            I,J=i0+2*a,j0+2*b; q=crit(g,(I+.5)/(2*n),J/(2*n),q0); E.append([md(H[I,J-1,m]-pred(g,z,q,x,y)) for m,(x,y) in enumerate(XY)] if q is not None else [np.nan]*4)
    return np.array(E)
if __name__=='__main__':
    for G,Ns in ((G1,(12,24,48,72,96)),(G2,(12,24,36,48,64))):
        g=G(); pts=[p for p in PT if crit(g,*p) is not None][:6]; 
        with ThreadPoolExecutor(2) as ex: T=dict(zip(Ns,ex.map(lambda n:table(g,n,200+7*n),Ns)))
        print("RES",G.__name__,"points",pts)
        for n in Ns:
            e=[abs(errs(g,n,T[n][0],p)).max() for p in pts]; print("RES  n",n,"pointwise",' '.join("%.3f"%x for x in e),"| max*sqrt n %.2f, rms*sqrt n %.2f"%(np.nanmax(e)*n**.5,np.sqrt(np.nanmean(np.square(e))*n)),flush=True)
