"""EXPLORATORY (after the fact): as twogas_joint4 but only sizes with verified accuracy < 1e-8, and m chosen per N as the multiple of 3 with the least negative deconvolved weight."""
from twogas_joint4 import *
import twogas_joint4 as J
for t in TS: C[t]=gasC(t,36)
D={}
for N in map(int,sys.argv[2:]):
    X=Hex(Hx(tau,.125),((3*N)//2,(3*N)//2,N)); m0=3*int(round(1.07*N/3)); acc=abs(cut(X,[-m0,m0])[0]-cut(rev(X),[-m0,m0])[0]).max()
    if acc>1e-8: print("RES skip N",N,"accuracy %.0e"%acc); continue
    best=max(((min(G.min() for G in Gs),m,Gs) for m in (m0-3,m0,m0+3) for Gs in [data(N,m)]),key=lambda z:z[0]); D[N]=best[2]; BASE[N]=np.unravel_index(np.argmax(D[N][0]),(M,M)); print("RES N",N,"accuracy %.0e m %d min G %.0e"%(acc,best[1],best[0]),flush=True)
for thr in (.02,.01,.005):
    s,mx,rm,n=joint(D,thr); s0,_,rm0,_=joint(D,thr,False); print("RES tau",tau,"thr",thr,"points",n,"params",len(s),"max %.3f rms %.4f (Q12=0 rms %.4f)"%(mx,rm,rm0),"Q11 %.3f Q22 %.3f Q12 %.3f | Q11+Q12 %.4f vs %.4f | Q11-Q12 %.3f"%(s[0],s[1],s[2],(s[0]+s[1])/2+s[2],2*np.pi/tau,(s[0]+s[1])/2-s[2]),flush=True)
Q=np.array([[s[0],s[2]],[s[2],s[1]]]); z=np.array([np.linalg.solve(Q,s[3+2*a:5+2*a])+np.array([w10(i) for i in BASE[N]])*-1 for a,N in enumerate(D)]); print("RES z1-z2 mod 1, z1+z2 mod 1:",[(N,round(float((v[0]-v[1])%1),3),round(float((v.sum()+.5)%1-.5),3)) for N,v in zip(D,z)])
