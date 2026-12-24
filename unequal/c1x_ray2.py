"""(C1_X) away from the liquid centre (registered 02:05): x = s(-1,1,0), the long axis towards the gas regions. Family-2 straight lines (zeta 5/6, eta 11/6, offset d -> small) and families 0,1.
Idea: a SYMMETRIC twist (same l on both gas windows) can use cuts from each window outwards, which never pass the liquid centre; if the family-2 gap is positive on those rays, the ratio method gives the symmetric component of grad F_1(0), and symmetry of the hexagon gives the antisymmetric one.
Prediction: gap > 0 for s beyond some s* < (gas centre)."""
import numpy as np
exec(open('c1x_centre.py').read().split("for d in (.02")[0])
AL=np.array([1/6,1/2,5/6])
def Fx(a,x,M=8001):
    Fr,_=line(a,M); v=S.y0+np.linspace(0,S.tau,M); u=a+1j*v
    return Fr+sum(x[k]*np.log(np.abs(g.t1(u-AL[k]))) for k in range(3))
d=.003
for dirn in ((1.,1.,-2.),(-1.,-1.,2.)):
  for s in (.1,.3,.5):
    x=s*np.array(dirn)
    gaps=[]
    for q,p in ((1/6,7/6),(3/2,1/2),(5/6,11/6)):
        z=min(Fx(q+d,x).min(),Fx(q-d,x).min()); e=max(Fx(p+d,x).max(),Fx(p-d,x).max()); gaps.append(z-e)
    print(dirn,"s %.1f gaps families 0,1,2: %s"%(s,np.round(gaps,4)),flush=True)
