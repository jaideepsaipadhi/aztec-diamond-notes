import numpy as np, glob
q=2/0.6995047422551102
def est(fn):
    p=np.loadtxt(fn)[:,1]; K=len(p); s=np.r_[p,p,p]; k0=int(np.argmax(np.convolve(s,np.ones(15),'same')[K:2*K]))
    mass=lambda m: sum(p[(k0+81*m+d)%K] for d in range(-40,41))
    Pm,P0,Pp=mass(-1),mass(0),mass(1)
    # use the larger satellite (the smaller is contaminated by local tails)
    if Pp>Pm: e=(1+np.log(Pp/P0)/(np.pi*q))/2
    else: e=-(1+np.log(Pm/P0)/(np.pi*q))/2
    return e,Pm,P0,Pp
E={(54,54,54):(-0.14862,)}
for fn in sorted(glob.glob('u9_*.log')):
    abc=tuple(int(x) for x in fn[3:-4].split('_')); e,Pm,P0,Pp=est(fn); E[abc]=(e,)
    print(abc,"P(-1)=%.3e P(0)=%.4f P(+1)=%.3e  e=%.4f"%(Pm,P0,Pp,e))
np.save('unit_e.npy',np.array([[*k,v[0]] for k,v in E.items()]))
