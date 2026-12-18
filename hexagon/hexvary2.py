import numpy as np, sys
import hex_lgv as H
from flint import ctx
wh,wv=np.load('hexw2.npy')
b=c=int(sys.argv[1]); which=sys.argv[2]
for m in range(-5,11):
    a=b+6*m if which=='a' else b
    bb=b+6*m if which=='b' else b
    cc=c+6*m if which=='c' else c
    X0=(bb+cc)//2; Y0=(a+cc)//2
    ctx.prec=max(1000,40*(a+bb+cc))
    blk=[(X0+i,Y0+j) for i in range(3) for j in range(3)]
    s=H.mean_occ(a,bb,cc,wh,wv,lambda X,Y: sum(1 for (x0,y0) in blk if X==x0 and Y<y0))
    print(which,a,bb,cc,X0,Y0,float(s.mid())/9,flush=True)
