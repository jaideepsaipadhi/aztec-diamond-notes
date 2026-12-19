import numpy as np, sys, pickle
sys.path.insert(0,'../code')
from gen_curve import Curve, complement, true_holes, oval_divisor_images
W=sys.argv[1]; wh,wv=np.load(W+'.npy')
def K(z,w):
    idx=lambda x,y:(x%3)*3+(y%3); M=np.zeros((9,9),complex)
    for x in range(3):
        for y in range(3):
            r=idx(x,y); M[r,idx(x,y)]+=1
            M[r,idx(x+1,y)]+=wh[x][y]*(z if x==2 else 1)
            M[r,idx(x+1,y+1)]+=wv[x][y]*(z if x==2 else 1)*(w if y==2 else 1)
    return M
cv=Curve(None,None,3,3,kfun=K); holes=true_holes(cv,complement(cv,rlim=7.0,n=161,nth=541)[0])
Sw,_=oval_divisor_images(cv,holes,K,list(range(9)),N=1024)
Sb,_=oval_divisor_images(cv,holes,lambda z,w:K(z,w).T,list(range(9)),N=1024)
d=pickle.load(open(W+'_abs.pkl','rb')); u00=list(d['uD'].values())[0]
uw=[float(u00+Sw[i][0]-Sw[0][0]) for i in range(9)]; ub=[float(u00+Sb[i][0]-Sw[0][0]) for i in range(9)]
print(W,"white",np.round(uw,4)); print(W,"black(rel)",np.round(ub,4))
pickle.dump(dict(uw=uw,ub=ub,Sw=[float(Sw[i][0]) for i in range(9)],Sb=[float(Sb[i][0]) for i in range(9)]),open(W+'_vdiv.pkl','wb'))
