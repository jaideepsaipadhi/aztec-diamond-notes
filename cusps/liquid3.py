import sys,numpy as np
from concurrent.futures import ProcessPoolExecutor
from liquid2 import *
def one(a):
    gi,n=a; g=(G1,G2)[gi](); pts=[PT[i] for i in ((0,1,2,3,4,5),(2,3,4,5,8,9))[gi]]; H,_=table(g,n,200+6*n); e=[];b=[]
    for p in pts:
        E=errs(g,n,H,p,2); e.append(np.sqrt(np.nanmean(E**2))); b.append(np.sqrt(np.nanmean(np.nanmean(E,0)**2)))
    return gi,n,e,b
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for gi,n,e,b in ex.map(one,((1,12),(0,24),(1,20),(0,40),(1,28),(1,36),(0,56),(1,44))): print("RES genus",gi+1,"n",n,"rms error in 5x5 blocks",' '.join("%.3f"%x for x in e),"| all: rms*sqrt n %.2f"%(np.sqrt(np.mean(np.square(e))*n)),"| block means",' '.join("%.3f"%x for x in b),"all %.3f"%np.sqrt(np.mean(np.square(b))),flush=True)
