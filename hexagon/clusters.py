import numpy as np, glob
K=54
for fn in ['d54_48.log','d54_51.log','d54_54.log','d54_57.log']+sorted(glob.glob('dd_*.log')):
    p=np.loadtxt(fn)[:,1]; k0=int(np.argmax(np.convolve(np.r_[p,p,p],np.ones(5),'same')[K:2*K]))
    mass=lambda m: sum(p[(k0+9*m+d)%K] for d in range(-4,5))
    P0,Pm,Pp=mass(0),mass(-1),mass(1)
    q=-np.log(Pm*Pp/P0**2)/(2*np.pi); e=np.log(Pp/Pm)/(4*np.pi*q)   # P(m) ∝ exp(-πq(m-e)^2)
    print("%-16s P(-1)=%.2e P(0)=%.4f P(+1)=%.2e  q=%.3f  e=%.4f"%(fn,Pm,P0,Pp,q,e))
