"""As multi2.py, but alpha angles 0,.42 (one wide gap) and gamma angles .60,.70: a large quasi-frozen region. Prediction unchanged. T_n there must sit at a vertex of the rhombus: all four Delta -> integers."""
import numpy as np, multi
from multi import *
import multi2
multi.al=lambda m:(0.,.42)[(m-1)%2]; multi.be=lambda m:.51; multi.ga=lambda m:(.60,.70)[(m-1)%2]; multi.de=lambda m:.85
multi.AL=(0.,.42); multi.BE=(.51,); multi.GA=(.60,.70); multi.DE=(.85,)
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for n,cr,f,Q,gas in ex.map(multi2.run,(12,20,28,36,48)):
            arcs={}
            for x in Q: arcs.setdefault(round(x[1],2),[]).append(x)
            print("n",n,"a_n^2 exact %.8f formula %.8f"%(-cr,-f),"| gas centre error","%.0e"%gas[1] if gas else 'no gas',"| quasi-frozen by gap midpoint (count, max, median error, deepest face and its Delta):",{k:(len(v),"%.0e"%max(x[2] for x in v),"%.0e"%np.median([x[2] for x in v]),min(v,key=lambda x:x[2])[0],tuple(float(a) for a in min(v,key=lambda x:x[2])[3])) for k,v in arcs.items()},flush=True)
