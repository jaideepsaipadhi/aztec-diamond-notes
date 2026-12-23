"""Facet location recomputed from the exponents of the weights themselves (fock.ex: a: i/2, beta: j/2-n, g: n-i/2, delta: -j/2). Same formula, same angles, same signs as registered in delta_genus2.py; only the test face changes."""
import sys,numpy as np
sys.path.insert(0,'../crossing')
from concurrent.futures import ProcessPoolExecutor
import facet2_hp as H
from delta_genus2 import f
def gap(j,X,Y,flip):
    u=f.c[j]+f.r[j]*np.exp(2j*np.pi*np.arange(400)/400); L=[np.log(np.abs(f.E(x,u))) for x in f.ang]; Y=1-Y if flip else Y; q=X*L[0]-(1-Y)*L[1]+(1-X)*L[2]-Y*L[3]; d=np.sign(np.roll(q,-1)-q); mx=q[(d<0)&(np.roll(d,1)>0)]; mn=q[(d>0)&(np.roll(d,1)<0)]; return mx.min()-mn.max() if len(mx)>=2 else -1
old=[(.2,.45),(.57,.76)]; print("FIX gap (from the weights' exponents) at the faces used before:",[round(float(gap(j,*old[j],False)),3) for j in (0,1)],"(-1 = not in the facet)")
new=[max((gap(j,X,Y,False),X,Y) for X in np.linspace(.02,.98,97) for Y in np.linspace(.02,.98,97)) for j in (0,1)]; print("FIX facet centres (gap,X,Y):",[tuple(np.round(b,3).tolist()) for b in new])
H.pts[:]=[b[1:] for b in new]
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for n,o in ex.map(H.job,(8,12,16,20,24,28,32,36)): print("FIX n",n,"error facet 1 %.1e, facet 2 %.1e"%(o[0][0],o[1][0]),"| facet 2 (Delta, prediction)",[(float(a),float(b)) for a,b in o[1][1]],flush=True)
