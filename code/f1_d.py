"""Driver for f1ad.c: exact facet means for windows of given size moving with the facet."""
import sys, subprocess, numpy as np
import f1_exact as FX
from spatial_avg import bfs_tree, coeffs_for, face_graph
def run(n, sizes=(12,24,48)):
    idx,E,F,steps,adj=face_graph(n); root,parent,order=bfs_tree(adj); sset=set(order)
    wins={}
    for key,(x0,x1,y0,y1) in FX.BOX.items():
        cx,cy={'f1':(n//3,n//4),'f2':(-n//3,-n//4)}[key]   # exact scaling, no rounding jitter
        for L in sizes:
            h=L//2; wins[f'{key}_{L}']=[f for f in order if cx-h<=f[0]<cx-h+L and cy-h<=f[1]<cy-h+L]
    co={k:(len(S),)+coeffs_for(S,parent,order,len(E)) for k,S in wins.items()}
    ks=list(co); C=np.array([co[k][2] for k in ks]).T; nz=np.nonzero(np.abs(C).sum(1))[0]
    lines=[' '.join(map(str,np.ravel(FX.WU))),' '.join(map(str,np.ravel(FX.WV)))]
    for i in nz:
        (a,b),(c,d)=E[i]; lines.append(f"{a} {b} {c} {d} "+' '.join('%.17g'%v for v in C[i]))
    out=subprocess.run(['./f1ad',str(n),str(len(ks))],input='\n'.join(lines),capture_output=True,text=True,check=True).stdout.split()
    dl=np.array(list(map(float,out)))
    return {k:(co[k][1]-4*dl[i])/co[k][0]/4*(-1)**n for i,k in enumerate(ks)}
if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        r=run(n); np.save(f'f1d_n{n}.npy',r); print(n,{k:round(float(v),7) for k,v in r.items()},flush=True)
