"""Second version: offset avg|f_3|/2 of the window (boundary height along the cuts), rigidity limit lam_r = one step round the window against the line tension of the gas."""
import sys,math,numpy as np
ARGS=sys.argv[1:]; sys.argv=['x']+ARGS[:3]
import macro as Mc; from macro import *
tau,t,eps=Mc.tau,Mc.t,Mc.eps
def lamr(eps):
    u=np.arange(4000)*2/4000; s=np.array([(1,-1,0),(1,0,-1),(0,1,-1),(-1,1,0),(-1,0,1),(0,-1,1)])*eps
    g=np.array([Mc.EL(u,tuple(v)) for v in s]); return g.max(1).sum(), -g.min(1).sum()
def limits(eps): Mc.eps=eps; r=Mc.lamc(),*lamr(eps); return r
if __name__=='__main__':
    if len(ARGS)==3:
        for e in (.1,.15,.2,.25,.3,.35,.4,.45,.5): r=limits(e); print("tau",tau,"eps %.2f"%e,"lam_c %.3f lam_r %.3f %.3f"%r,"usable d/N up to %.3f"%(tau*min(r)/4/math.pi))
        sys.exit()
    r=limits(eps); lm=min(r); print("RES tau",tau,"t",t,"eps %.3f"%eps,"lam_c %.3f lam_r %.3f %.3f"%r,"| largest d/N at .8: %.4f"%(.8*tau*lm/4/math.pi),flush=True); fr=(-.8,-.5,-.2,.2,.5,.8,1.6)
    for N in map(int,ARGS[3:]):
        m=int(round(eps*N)); f3=[abs(a+b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]; off=sum(f3)/len(f3)/2
        mean,o=run(N,[f*lm for f in fr]); g=[v[0]+f*lm*N*off for f,v in zip(fr,o)]
        print("RES N",N,"E hbar-centre %.6f"%(mean+off),"| lam/lam_max: remainder [t+.05]:"," ".join("%.1f: %.4f [%.3f]"%(f,v-LG(N,f*lm*N,t),v-LG(N,f*lm*N,t+.05)) for f,v in zip(fr,g)),"| sign",all(s>0 for _,s in o),flush=True)
