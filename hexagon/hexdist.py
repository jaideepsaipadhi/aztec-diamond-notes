import numpy as np, sys
from hex_cf import pmf
wh,wv=np.load(sys.argv[1]); a,b,c=map(int,sys.argv[2:5]); X0,Y0=(b+c)//2,(a+c)//2
blk=[(X0+i,Y0+j) for i in range(3) for j in range(3)]
cf=lambda X,Y: sum(1 for (p,q) in blk if X==p and Y<q)
center=int(sys.argv[5])
p=pmf(a,b,c,wh,wv,cf,K=int(sys.argv[6]),center=center)
for m in range(0,K) if False else range(0,int(sys.argv[6])):
    print(m, repr(float(p[m])))
