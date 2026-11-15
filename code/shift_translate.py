import sys; sys.path.insert(0,'/home/claude/aztec-diamond-notes/code')
import numpy as np
import g3_sample as GS
from g3_facets import detect_oriented
from g3_measure import height_profile, tree_arrays
from spatial_avg import STEP, bfs_tree, coeffs_for, face_graph
from shift_g3 import fit_shift3
ImB=np.load('g3_best_ImB.npy')
def run(n,dx,dy,K,seed):
    wu=[[GS.WU[(x+dx)%2][(y+dy)%4] for y in range(4)] for x in range(2)]
    wv=[[GS.WV[(x+dx)%2][(y+dy)%4] for y in range(4)] for x in range(2)]
    idx,E,F,steps,adj=face_graph(n); root,parent,order=bfs_tree(adj)
    pidx,pe,ps,pp=tree_arrays(order,parent); levels,_,EE=GS.build_levels(n,wu,wv); nE=len(EE)
    Hp=height_profile(n,levels,E,order,pidx,pe,ps,pp,400,seed-1)
    facets,sigma,bad=detect_oriented(order,pidx,Hp.var(0),Hp.mean(0))
    if facets is None: print(n,dx,dy,'detect failed',bad); return
    co=[(len(s),)+coeffs_for(s,parent,order,nE) for s,_ in facets]
    Z=np.zeros((K,3)); rng=np.random.default_rng(seed)
    for i in range(K):
        M=GS.sample(n,levels,nE,rng)
        for j,(nS,A,c) in enumerate(co): Z[i,j]=(A-4*(c@M))/nS
    z=Z*sigma; R=np.round((z-np.median(z,0))/STEP); R=(R-np.round(np.median(R,0))).astype(int)
    obs={tuple(int(x) for x in a):int(b) for a,b in zip(*np.unique(R,axis=0,return_counts=True))}
    e=fit_shift3(obs,ImB)%1
    print(n,(dx,dy),'sigma',sigma,[len(s) for s,_ in facets],np.round(e,4),flush=True)
n=int(sys.argv[1])
for a in sys.argv[2:]:
    dx,dy=map(int,a.split(',')); run(n,dx,dy,4000,20261020+131*n)
