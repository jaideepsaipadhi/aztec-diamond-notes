"""Rows on the straight cut x(1,-1,0), both directions, against J rows and near columns. Needs: (i) double parts: zeta level >= 0 on circles round p of the row chart, eta level <= 0; (ii) local parts decay: on Re u=p_2 (x>0) or Re u=al_1 (x<0) F_0-F_x <= -|x|X.
For x<0 the row chart of blacks is 1 (argmin n), eta chart of whites is 2."""
import numpy as np
from hexinv import Hx,AL,s_
from ineq import ser
for tau in (.3,.6,1.):
    h=Hx(tau,0.); v=1j*np.linspace(1e-6,tau/2,4001); F=lambda x,u:sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u)))+x[k]*np.log(abs(h.E(AL[k],u))) for k in range(3)); X=-ser(tau,.5)[1]; o=[]
    for x in (-.9,-.5,-.2,.2,.5,.9):
        c=(x,-x,0); S=lambda u:sum(c[k]*np.log(abs(h.E(AL[k],u))) for k in range(3))
        lev={a:(F(c,a+v).min(),F(c,a+v).max()) for a in (0.,1/3,2/3,1.,4/3,5/3)}; best_z=[(round(a,2),round(l[0],3)) for a,l in lev.items()]
        # zeta circle round p_2=1/2 (x>0): loops 1/3 and q3=5/6 ; round p_1=7/6 (x<0): loops 4/3 and q3=5/6
        z=min(F(c,(1/3 if x>0 else 4/3)+v).min(),F(c,5/6+v).min()); e=max(F(c,(1/3 if x>0 else 4/3)+v).max(),F(c,-1/6+v).max()); loc=(-S((1/2 if x>0 else 1/6)+v)).max()+abs(x)*X; o.append("x %.1f: zeta %.1e eta %.1e local+|x|X %.1e"%(x,z,e,loc))
    print("RESULT tau",tau,'; '.join(o))
