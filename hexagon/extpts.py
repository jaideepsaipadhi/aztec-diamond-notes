import numpy as np, sys, pickle
sys.path.insert(0,'../code')
from gen_curve import Curve, complement, true_holes, _aper
W=sys.argv[1]; wh,wv=np.load(W+'.npy')
def K(z,w):
    idx=lambda x,y:(x%3)*3+(y%3); M=np.zeros((9,9),complex)
    for x in range(3):
        for y in range(3):
            r=idx(x,y); M[r,idx(x,y)]+=1
            M[r,idx(x+1,y)]+=wh[x][y]*(z if x==2 else 1)
            M[r,idx(x+1,y+1)]+=wv[x][y]*(z if x==2 else 1)*(w if y==2 else 1)
    return M
cv=Curve(None,None,3,3,kfun=K); holes=true_holes(cv,complement(cv,rlim=7.0,n=161,nth=541)[0]); ints=cv.interior
OA=np.array([_aper(cv,h,ints) for h in holes]); OAinv=np.linalg.inv(OA)
N=2048; k=np.fft.fftfreq(N,1.0/N)
phis,r1,r2,sz,sw=cv.oval(holes[0],N); z=sz*np.exp(r1); w_=sw*np.exp(r2)
dz=z*np.real(np.fft.ifft(1j*k*np.fft.fft(r1))); Pw=cv.Pw(z,w_)
f=np.array([z**a*w_**b/(z*w_*Pw)*dz for (a,b) in ints]).real
fh=np.fft.fft(f[0]); mean=fh[0].real/N; g=fh.copy(); g[0]=0
anti=np.where(k!=0,g/(1j*k+1e-300),0); Fi=np.real(np.fft.ifft(anti)); F=Fi-Fi[0]+mean*phis
S=F*OAinv[0,0]   # oval-reference Abel coordinate along the compact oval
def at(p): return float(S[p])
ext={'zmax':at(int(np.argmax(abs(z)))),'zmin':at(int(np.argmin(abs(z)))),'wmax':at(int(np.argmax(abs(w_)))),'wmin':at(int(np.argmin(abs(w_))))}
print(W,{k_:round(v,5) for k_,v in ext.items()})
pickle.dump(ext,open(W+'_ext.pkl','wb'))
