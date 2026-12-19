import numpy as np
from scipy.integrate import quad
import sys; a1,a2=float(sys.argv[1]),float(sys.argv[2]); beta=(1+a1+a2)**3/(27*a1*a2)-1; Q=27*(1+beta)
Pl=lambda z,l:3*(l-z-1)**2-Q*z
roots=lambda z: np.roots([1,-3*(z+1),3*(z+1)**2-Q*z,-(z+1)**3])
lam1=lambda z: max(roots(z),key=abs).real
f1=lambda z: 1/Pl(z,lam1(z))
I=quad(f1,1,50,limit=400)[0]+quad(lambda t: f1(1/t)/t**2,1e-12,1/50,limit=400)[0]; c=1/(6*I)
zmin=1+2*beta-2*np.sqrt(beta*(1+beta)); zmax=1+2*beta+2*np.sqrt(beta*(1+beta))
oval=lambda z: sorted([x.real for x in sorted(roots(z),key=abs)[:2]])
# bounded oval: upper branch oval(z)[1] (closer to 0) and lower branch oval(z)[0]; traverse from B1(zmax) along branch b to z
def xrel(z,l):
    b=int(np.argmin([abs(x-l) for x in oval(z)]))
    D=c*quad(lambda s:1/Pl(s,oval(s)[b]),z,zmax,limit=400)[0]
    return b,D
pts={'col1':(a1,-a2)}
res={}
for k,(z,l) in pts.items():
    b,D=xrel(z,l); res[k]=(b,D); print(k,"branch",b,"D=int_z^zmax",round(D,6))
# consistency: oval total length should be 1 in normalised units
tot=c*(quad(lambda s:1/Pl(s,oval(s)[0]),zmin,zmax,limit=400)[0]-quad(lambda s:1/Pl(s,oval(s)[1]),zmin,zmax,limit=400)[0])
print("oval period (should be ±1):",tot)
import json; json.dump({k:[int(v[0]),float(v[1])] for k,v in res.items()},open('kq2_%s_%s.json'%(sys.argv[1],sys.argv[2]),'w'))
AR1=c*quad(f1,1,zmax)[0]
pred=[(19/24-2*(((0.5-AR1)/2+k*0.5+res['col1'][1])%1)+.5)%1-.5 for k in (0,1)]
print("check P(a1,-a2)=",(-a2-a1-1)**3-Q*(-a2)*a1)
print("PREDICTION e0(54,54,54) =",pred)
json.dump({'pred':pred},open('prereg_e0_%s_%s.json'%(sys.argv[1],sys.argv[2]),'w'))
