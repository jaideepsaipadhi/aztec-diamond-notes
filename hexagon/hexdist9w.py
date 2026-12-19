import numpy as np, sys
from hex_cf import pmf
wh,wv=np.load(sys.argv[1]); a,b,c=map(int,sys.argv[2:5]); X0,Y0=int(sys.argv[6]),int(sys.argv[7])
blk=[(X0+i,Y0+j) for i in range(9) for j in range(9)]
cf=lambda X,Y: sum(1 for (p,q) in blk if X==p and Y<q)
center=int(round(81*(-(X0+4)/3+2*(Y0+4)/3)))
K=int(sys.argv[5]); p=pmf(a,b,c,wh,wv,cf,K=K,center=center)
for m in range(K): print(m, repr(float(p[m])))
