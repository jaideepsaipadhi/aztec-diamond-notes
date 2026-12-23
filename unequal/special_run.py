import sys,re
import numpy as np
from onegas_weight import tab
def centre(a,tau):
    F,l,D=tab(a,tau,1200); best=(-9,0)
    for k in range(1,int(a[2]/2)):
        f=F+k*(l[0]+l[1]-2*l[2]); mx=np.sort(f[(f>np.roll(f,1))&(f>=np.roll(f,-1))]); mn=np.sort(f[(f<np.roll(f,1))&(f<=np.roll(f,-1))])
        if len(mx)==3: best=max(best,(mx[0]-mn[-1],k))
        elif len(mx)==2: best=max(best,(mx[0]-mn[-1],k))
    return best
if __name__=="__main__":
    for tau,S in ((.4,((8,14),(11,19),(15,26),(22,38),(26,45),(37,64),(11,20),(15,28),(22,40),(22,36))),(.3,((8,15),(17,32),(25,47),(34,64)))):
        for b,a3 in S: g,k=centre((b,b,a3),tau); print(tau,(b,b,a3),"b/a3 %.4f"%(b/a3),"best k",k,"gap %.2f"%g)
