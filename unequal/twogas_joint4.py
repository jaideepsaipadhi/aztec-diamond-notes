import sys
from twogas_joint3 import *
from scipy.optimize import lsq_linear
w10=lambda a:(a+M//2)%M-M//2
def joint(D,thr,q12=True):   # D: {N: list of G}; linear in (Q11,Q22,Q12, Q z_N)
    Ns=list(D); R=[];y=[]
    for a,N in enumerate(Ns):
        for t,G in zip(TS,D[N]):
            idx=[(i,j) for i in range(M) for j in range(M) if G[i,j]>thr]; ks=max(idx,key=lambda v:G[v])
            c0=np.array([w10(i) for i in BASE[N]])
            def r(v):
                k=np.array([w10(v[0]-BASE[N][0]),w10(v[1]-BASE[N][1])],float); o=np.zeros(3+2*len(Ns)); o[0]=-.5*k[0]**2-k[0]*t; o[1]=-.5*k[1]**2-k[1]*t; o[2]=-k[0]*k[1]-(k[0]+k[1])*t; o[3+2*a:5+2*a]=-k; return o
            for v in idx:
                if v!=ks: R.append(r(v)-r(ks)); y.append(np.log(G[v]/G[ks]))
    R=np.array(R);y=np.array(y); 
    if not q12: R[:,2]=0
    s=np.linalg.lstsq(R,y,rcond=None)[0]; e=R@s-y; return s,abs(e).max(),np.sqrt((e**2).mean()),len(y)
BASE={}
if __name__=='__main__':
    for t in TS: C[t]=gasC(t,42)
    D={}
    for N in range(40,57,2):
        m=3*int(round(1.07*N/3)); D[N]=data(N,m); BASE[N]=np.unravel_index(np.argmax(D[N][0]),(M,M))
    for thr in (.01,.003):
        s,mx,rm,n=joint(D,thr); s0,mx0,rm0,_=joint(D,thr,False); Q=np.array([[s[0],s[2]],[s[2],s[1]]]); print("RES tau",tau,"thr",thr,"points",n,"parameters",len(s),"| max misfit %.3f rms %.4f (Q12=0: %.3f %.4f)"%(mx,rm,mx0,rm0),"| Q11 %.3f Q22 %.3f Q12 %.3f"%(Q[0,0],Q[1,1],Q[0,1]),"Q11+Q12 %.4f, 2pi/tau %.4f"%((Q[0,0]+Q[1,1])/2+Q[0,1],2*np.pi/tau),"Q11-Q12 %.3f"%((Q[0,0]+Q[1,1])/2-Q[0,1]),flush=True)
        if thr==.01: print("RES   z_N mod 1:",{N:tuple(np.round(np.linalg.solve(Q,s[3+2*a:5+2*a])%1,3)) for a,N in enumerate(D)},"min G %.0e"%min(G.min() for Gs in D.values() for G in Gs))
