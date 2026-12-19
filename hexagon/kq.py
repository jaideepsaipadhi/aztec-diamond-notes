import numpy as np
from scipy.integrate import quad
a1,a2=2.0,0.7; beta=(1+a1+a2)**3/(27*a1*a2)-1; Q=27*(1+beta)
Pl=lambda z,l:3*(l-z-1)**2-Q*z
roots=lambda z: np.roots([1,-3*(z+1),3*(z+1)**2-Q*z,-(z+1)**3])
lam1=lambda z: max(roots(z),key=abs).real
f1=lambda z: 1/Pl(z,lam1(z))
I=quad(f1,1,50,limit=400)[0]+quad(lambda t: f1(1/t)/t**2,1e-12,1/50,limit=400)[0]; c=1/(6*I)
zmin=1+2*beta-2*np.sqrt(beta*(1+beta)); zmax=1+2*beta+2*np.sqrt(beta*(1+beta))
AR1=c*quad(f1,1,zmax)[0]
def oval(z):
    r=sorted(roots(z),key=abs)[:2]; return sorted([x.real for x in r])
zs,ls=a1,-a1/a2; o=oval(zs); br=int(np.argmin([abs(x-ls) for x in o]))
print("beta",beta,"zmax",zmax,"A(R1)",AR1,"oval roots at z*",o,"lam*",ls,"branch",br)
D=c*quad(lambda z:1/Pl(z,oval(z)[br]),zs,zmax,limit=400)[0]
for k in (0,1):
    xB1=((0.5-AR1)/2+k*0.5)%1
    print("k",k,"x(B1) %.6f"%xB1,"x(Q*) %.6f or %.6f"%((xB1-D)%1,(xB1+D)%1))
