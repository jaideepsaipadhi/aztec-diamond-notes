"""Step 1: sign of h under u->u+2 on the outer oval (expected +1, so kappa -> -kappa because Th_odd(D+(1,1)) = -Th_odd(D)); vertical multiplier of the theta quotient."""
from szego2 import *
for tau,a in ((.4,(1.5,1.5,1.)),(.65,(1.5,1.5,1.)),(.4,(2.,1.75,1.25))):
    S=Sz(tau,a,.1); n=int(round(2/S.dx)); r=np.exp(.5j*(S.hp[n:]-S.hp[:-n])); D=np.array([[.13],[.31]]); z=np.array([[.2],[-.4]]); Qi=np.linalg.inv(S.Q); out=[]
    for j in (0,1):
        w=2j*np.pi*Qi[:,j:j+1]; q=(S.th(D+z+w)/S.th(D+w,True))/(S.th(D+z)/S.th(D,True)); out.append(q[0]/np.exp(-2j*np.pi*z[j,0]))
    print("RES tau",tau,"a",a,"h(u+2)/h(u) in [%.6f,%.6f]"%(r.real.min(),r.real.max()),"Th_odd(D+(1,1))/Th_odd(D) %.6f"%(S.th(D+1,True)/S.th(D,True))[0],"vertical multiplier / e^{-2 pi i z_j}:",np.round(out,6),"periods of da on O_1: 1,0 by construction; int_V nu = i*",np.round(2*np.pi*Qi,4).tolist())
