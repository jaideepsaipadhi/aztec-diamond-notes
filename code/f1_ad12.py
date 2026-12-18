"""Exact facet means along one alignment class n = 96 + 12 j, windows = unions of whole 12x12 periods."""
import sys, numpy as np
import f1_ad as AD, f1_exact as FX
from spatial_avg import bfs_tree, coeffs_for, face_graph
def run(n):
    idx,E,F,steps,adj=face_graph(n); root,parent,order=bfs_tree(adj)
    wins={}
    for key,(x0,x1,y0,y1) in FX.BOX.items():
        cx,cy=round((x0+x1)/2*n),round((y0+y1)/2*n); a,b,c,d=cx-6,cx+5,cy-6,cy+5
        wins[key]=[f for f in order if a<=f[0]<=b and c<=f[1]<=d]
    co={k:(len(S),)+coeffs_for(S,parent,order,len(E)) for k,S in wins.items()}
    ks=list(co); d=AD.cdotEM(n,[co[k][2] for k in ks],E,FX.WU,FX.WV)
    return {k:((co[k][1]-4*d[i])/co[k][0]/4*(-1)**n, co[k][0]) for i,k in enumerate(ks)}
for n in map(int,sys.argv[1:]):
    r=run(n); np.save(f'f1ad12_n{n}.npy',r); print(n,r,flush=True)
