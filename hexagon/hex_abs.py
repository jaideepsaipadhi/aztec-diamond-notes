"""Genus-1 lozenge model: L (tentacle Abel images), KO divisor of w_00, and absolute Re u(D) from a diagonal tentacle."""
import numpy as np, sys, pickle
sys.path.insert(0,'../code')
from gen_curve import Curve, complement, true_holes, unbounded_reps, abel_infinity_map, _aper, oval_divisor_images
import abs_curve_setup as S, abs_abel as A
wh,wv=np.load(sys.argv[1])
def K(z,w):
    idx=lambda x,y:(x%3)*3+(y%3); M=np.zeros((9,9),complex)
    for x in range(3):
        for y in range(3):
            r=idx(x,y); M[r,idx(x,y)]+=1
            M[r,idx(x+1,y)]+=wh[x][y]*(z if x==2 else 1)
            M[r,idx(x+1,y+1)]+=wv[x][y]*(z if x==2 else 1)*(w if y==2 else 1)
    return M
cv=Curve(None,None,3,3,kfun=K); holes=true_holes(cv,complement(cv,rlim=7.0,n=161,nth=541)[0]); ints=cv.interior
B,_,_=cv.period_matrix(holes); sides,reps=unbounded_reps(cv); unb=[(float(np.arctan2(x[1],x[0])),x) for _,x in reps]
L,_=abel_infinity_map(cv,holes,(holes,unb))
print("ImB",B.imag[0,0],"angles",[round(a,3) for a,_ in unb]); print("L",np.round(L,4))
OA=np.array([_aper(cv,h,ints) for h in holes]); OAinv=np.linalg.inv(OA)
for M_ in (S,A): M_.cv,M_.holes,M_.OAinv,M_.ints=cv,holes,OAinv,ints
diag=np.array([cv.mon.get((a,a),0) for a in range(4)],complex); sroots=np.roots(diag[::-1])
print("diagonal tentacle zw values",np.round(sroots,4))
N=1024; _,info=oval_divisor_images(cv,holes,K,[0],N=N); jh,pos,_=info[0][0]
phis,r1,r2,sz,sw=cv.oval(holes[jh],N); p=int(pos)%N; f=pos-int(pos)
z0=sz*np.exp(r1[p]*(1-f)+r1[(p+1)%N]*f); w0=sw*np.exp(r2[p]*(1-f)+r2[(p+1)%N]*f); z0=A.newton_z(complex(z0),complex(w0)); print("D =",z0,w0)
res={}
for s in sroots:
    for th in np.linspace(0.1,2*np.pi-0.1,40):
        for bend in (0,.5,-.5,1,-1,1.5,-1.5,2,-2):
            R=1e5; W0=R*np.exp(1j*th); ss=np.linspace(0,1,4000)
            path=np.exp(np.log(W0)*(1-ss)+np.log(complex(w0))*ss+1j*bend*np.sin(np.pi*ss))
            I,zend,_=A.integrate(path,complex(s)/W0)
            if abs(zend-z0)<1e-6*max(1,abs(z0)): res[complex(s)]=float(I.real[0]%1); break
        if complex(s) in res: break
    print("base tentacle zw=%s: Re u(D) = %s"%(np.round(s,4),res.get(complex(s))))
pickle.dump(dict(ImB=B.imag[0,0],L=L,unb=unb,sides=sides,sroots=sroots,uD=res),open(sys.argv[1].replace('.npy','_abs.pkl'),'wb'))
