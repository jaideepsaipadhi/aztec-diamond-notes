"""Stable exact E[c.M] by forward-mode differentiation of log Z through the urban-renewal
descent (all operations positive, no cancellation): d/dlam log Z(w e^{lam c}) = c.E[M]."""
import sys, numpy as np
import g3_sample as GS
import genshuffle as G
from spatial_avg import bfs_tree, coeffs_for, face_graph
import f1_exact as FX
def cdotEM(n, cvecs, E, WU, WV):
    D=len(cvecs)
    w={e:float(GS.weight(e,WU,WV)) for e in GS._edges(n)}
    pos={e:i for i,e in enumerate(E)}
    dw={e:np.array([cv[pos[e]] for cv in cvecs])*w[e] if e in pos else np.zeros(D) for e in w}
    dlog=np.zeros(D)
    for m in range(n,0,-1):
        nw,ndw={},{}
        for f in GS._faces(m):
            (b,t),(l,r)=G.face_edges(f)
            al,ga,be,de=w[b],w[t],w[l],w[r]; dal,dga,dbe,dde=dw[b],dw[t],dw[l],dw[r]
            DP=al*ga+be*de; dDP=dal*ga+al*dga+dbe*de+be*dde
            dlog+=dDP/DP
            if m==1: continue
            for e,num,dnum in ((b,ga,dga),(t,al,dal),(l,de,dde),(r,be,dbe)):
                nw[e]=num/DP; ndw[e]=(dnum*DP-num*dDP)/DP**2
        if m>1:
            keep=set(GS._edges(m-1)); w={e:nw[e] for e in keep}; dw={e:ndw[e] for e in keep}
    return dlog
def run(n):
    idx,E,F,steps,adj=face_graph(n); root,parent,order=bfs_tree(adj)
    wins={}
    for key,(x0,x1,y0,y1) in FX.BOX.items():
        wins[key+'_orig']=[f for f in order if x0*n<=f[0]<=x1*n and y0*n<=f[1]<=y1*n]
        cx,cy=(x0+x1)/2*n,(y0+y1)/2*n   # fixed-size window, whole periods, anchored to the weight lattice
        X0=int(np.floor(cx/12))*12-6; Y0=int(np.floor(cy/12))*12-6
        wins[key+'_per']=[f for f in order if X0<=f[0]<X0+12 and Y0<=f[1]<Y0+12]
    co={k:(len(S),)+coeffs_for(S,parent,order,len(E)) for k,S in wins.items()}
    keys=list(co); d=cdotEM(n,[co[k][2] for k in keys],E,FX.WU,FX.WV)
    return {k:(co[k][1]-4*d[i])/co[k][0]/4*(-1)**n for i,k in enumerate(keys)}
if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        r=run(n); np.save(f'f1ad_n{n}.npy',r); print(n,{k:round(float(v),6) for k,v in r.items()},flush=True)
