import numpy as np
from hexsurf import *
def allcrit(h,N,f):
    e=[(AL[k],f[k]/N+s_[k]) for k in range(3)]+[(AL[k]+1,f[k]/N-s_[k]) for k in range(3)]; hh=1e-5; g=lambda u:sum(c*(np.log(h.Eh(a,u+hh)/h.Eh(a,u))-np.log(h.Eh(a,u-hh)/h.Eh(a,u))) for a,c in e)/(2*hh); T=h.tau; o=[]
    v=np.real(g(np.arange(900)/450+1j*T/2)); nz=int((np.sign(v)!=np.sign(np.roll(v,1))).sum())
    rng=np.random.default_rng(3)
    for k in range(60):
        u=2*rng.random()+1j*rng.random()*T/2
        for _ in range(50):
            s=g(u)*2e-4/(g(u+1e-4)-g(u-1e-4)); u-=s*min(1,.1/abs(s))
            if abs(s)<1e-10: break
        if abs(g(u))<1e-5 and .01*T<u.imag<.49*T:
            u=u.real%2+1j*u.imag
            if all(abs(u-w)>1e-4 for w in o): o.append(u)
    return nz,o
if __name__=='__main__':
    for tau,t,N in ((.6,.2,16),(1.2,.2,16)):
        h,D,_=build(tau,t,N)
        for f in ((7,-3,-4),(9,-4,-5),(11,-5,-6),(-9,4,5),(-11,5,6),(8,-8,0),(10,-10,0),(12,-6,-6),(4,5,-9)):
            nz,o=allcrit(h,N,f); print("tau",tau,"f",f,"inner zeros",nz,"upper zeros",np.round(o,3).tolist(),end=' ')
            for c in o: print("| max err %.3f"%max(abs(md(delta(D,N,f,i,j)-pred(h,N,c,i,j))) for i in range(3) for j in range(3)),"by pair",np.round([[md(delta(D,N,f,i,j)-pred(h,N,c,i,j)) for j in range(3)] for i in range(3)],2).tolist(),end=' ')
            print()
