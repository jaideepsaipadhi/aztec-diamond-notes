"""Exact facet means E[Zbar] for the genus-2 BN model (no sampling noise),
for the original BOX windows and for windows snapped to whole weight periods (12)."""
import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
import g3_sample as GS
from bn_frame import sampler_weights
from spatial_avg import bfs_tree, coeffs_for, face_graph
al,be,ga=np.load('bn23_t20_weights.npy'); WU,WV=sampler_weights(al,be,ga,2,3)
WU,WV=WU.tolist(),WV.tolist()
BOX={'f1':(0.24,0.38,0.17,0.33),'f2':(-0.38,-0.24,-0.29,-0.13)}
P=12
def snap(a,b,n):  # whole periods inside [a n, b n]
    lo=int(np.ceil(a*n/P))*P; hi=int(np.floor(b*n/P))*P-1; return lo,hi
def run(n):
    idx,E,F,steps,adj=face_graph(n); root,parent,order=bfs_tree(adj)
    V=sorted(GS._verts(n)); Bv=[v for v in V if (v[0]+v[1])%2==0]; Wv=[v for v in V if (v[0]+v[1])%2]
    bi={v:i for i,v in enumerate(Bv)}; wi={v:i for i,v in enumerate(Wv)}
    rows,cols,vals,info=[],[],[],[]
    for e in E:
        p,q=e; val=GS.weight(e,WU,WV); ph=1.0 if q[0]==p[0]+1 else 1j
        b,w=(p,q) if (p[0]+p[1])%2==0 else (q,p)
        rows.append(bi[b]); cols.append(wi[w]); vals.append(val*ph); info.append((bi[b],wi[w],val*ph))
    K=sp.csc_matrix((vals,(rows,cols)),shape=(len(Bv),len(Wv))); lu=sla.splu(K)
    wins={}
    for key,(x0,x1,y0,y1) in BOX.items():
        wins[key+'_orig']=[f for f in order if x0*n<=f[0]<=x1*n and y0*n<=f[1]<=y1*n]
        (a,b),(c,d)=snap(x0,x1,n),snap(y0,y1,n)
        wins[key+'_snap']=[f for f in order if a<=f[0]<=b and c<=f[1]<=d]
    co={k:(len(S),)+coeffs_for(S,parent,order,len(E)) for k,S in wins.items()}
    need=np.unique(np.nonzero(sum(np.abs(c[2]) for c in co.values()))[0])
    bs=sorted({info[i][0] for i in need}); col={b:j for j,b in enumerate(bs)}
    Pe=np.zeros(len(E))
    for s in range(0,len(bs),400):
        chunk=bs[s:s+400]; R=np.zeros((K.shape[0],len(chunk)),complex)
        for j,b in enumerate(chunk): R[b,j]=1
        X=lu.solve(R)
        for i in need:
            b,w,kv=info[i]
            if s<=col[b]<s+400: Pe[i]=(kv*X[w,col[b]-s]).real
    return {k:(A-4*(c@Pe))/nS/4*(-1)**n for k,(nS,A,c) in co.items()}
if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        r=run(n); np.save(f'f1ex_n{n}.npy',r); print(n,{k:round(v,5) for k,v in r.items()},flush=True)
