"""macro2 with quadruple precision determinants (qdet.c), and the constant c of the gas (mean height of the window) reported separately."""
import sys,subprocess
import macro2 as M2; from macro2 import *
def runq(N,lams):
    X=Hex(Hx(tau,t),(N,)*3); m=int(round(eps*N)); co={}; fc=[(a,b,-a-b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]
    for f in fc:
        for j in range(3*N):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: k=(X.iw[w],X.ib[b]); co[k]=co.get(k,0)+1
    C=np.array([co.get((a,b),0)/len(fc) for a,b in zip(X.r.tolist(),X.c.tolist())]); off=sum(abs(f[2]) for f in fc)/len(fc)/2; h=1e-4; L=np.array([0.,h,-h]+[l*N for l in lams])
    buf=np.array([len(X.W),len(X.r),len(L)],np.int32).tobytes()+X.r.astype(np.int32).tobytes()+X.c.astype(np.int32).tobytes()+X.v.astype(float).tobytes()+C.tobytes()+L.tobytes()
    o=np.frombuffer(subprocess.run(['/tmp/qdet'],input=buf,capture_output=True).stdout).reshape(-1,2); G=o[:,0]-o[0,0]-L*(N/2-off); return (G[1]-G[2])/(2*h),G[3:],(o[:,1]==o[0,1]).all()
if __name__=='__main__':
    r=limits(eps); lm=min(r); fr=(-.8,-.5,-.2,.2,.5,.8,1.6); print("RES tau",tau,"t",t,"eps %.3f"%eps,"lam_c %.3f lam_r %.3f"%r[:2],"| largest d/N at .8: %.4f"%(.8*tau*lm/4/math.pi),flush=True)
    for N in map(int,ARGS[3:]):
        mean,G,s=runq(N,[f*lm for f in fr]); R=np.array([g-LG(N,f*lm*N,t) for f,g in zip(fr,G)]); od=[(R[5-i+0]-R[i])/2 if i<3 else 0 for i in range(3)]; ev=[(R[5-i]+R[i])/2 for i in range(3)]
        print("RES N",N,"c=E hbar-centre %.6f"%mean,"| remainder:"," ".join("%.1f: %.4f"%z for z in zip(fr,R)),"| odd part/(lam N) at .8,.5,.2: "+" ".join("%.6f"%(o/(f*lm*N)) for o,f in zip(od,(.8,.5,.2))),"| even part: "+" ".join("%.4f"%e for e in ev),"| signs",s,flush=True)
