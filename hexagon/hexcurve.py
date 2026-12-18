"""Spectral curve of the 3x3-periodic lozenge model (path weights wh, wv) and its period matrix."""
import numpy as np, sys
sys.path.insert(0,'../code')
from gen_curve import Curve, complement, true_holes
wh,wv=np.load(sys.argv[1])
def K(z,w):
    idx=lambda x,y:(x%3)*3+(y%3); M=np.zeros((9,9),complex)
    for x in range(3):
        for y in range(3):
            r=idx(x,y); M[r,idx(x,y)]+=1
            M[r,idx(x+1,y)]+=wh[x][y]*(z if x==2 else 1)
            M[r,idx(x+1,y+1)]+=wv[x][y]*(z if x==2 else 1)*(w if y==2 else 1)
    return M
for sz,sw in ((1,1),(-1,1),(1,-1),(-1,-1)):
    kf=lambda z,w: K(sz*z,sw*w)
    cv=Curve(None,None,3,3,kfun=kf)
    try:
        holes=true_holes(cv,complement(cv,rlim=7.0,n=161,nth=541)[0])
    except Exception as ex: print(sz,sw,"err",ex); continue
    print("signs",sz,sw,"genus",cv.g,"holes",len(holes))
    if len(holes)==cv.g and cv.g>0:
        B,_,_=cv.period_matrix(holes); print("  B =",B, " 1/ImB=%.4f 2/ImB=%.4f 1/(2ImB)=%.4f"%(1/B.imag[0,0],2/B.imag[0,0],0.5/B.imag[0,0]))
