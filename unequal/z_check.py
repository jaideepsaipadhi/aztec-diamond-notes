# argument z of the theta function in the kernel against the central value t (theta_4 convention, centre value of theta_3 = t+1/2): z = -t (n=1,2), 1/2-t (n=0,3 mod 4)
import sys; sys.path.insert(0,'../crossing'); from fock import *
off=lambda n: 0. if n%2==0 else .25
for n in range(4,12):
    ft=.1; z=(-ft+n*.25)%1; t=(ft+off(n)-.5)%1; print("n",n,"n mod 4",n%4,"z from the exact kernel formula %.3f"%z,"| formula (z) in the paper %.3f"%(((-t) if n%4 in (1,2) else .5-t)%1))
