"""Fit G(b,w) = 2Re[alpha T1 + beta T2] over 21 b near x and 7 w near y (147 entries). Expected alpha, beta -> +-1 (same sign)."""
from centre7 import rev
from centre6 import *
tau,a=float(sys.argv[1]),(1.5,1.5,1.); t=.1
off=[(0,0,0),(1,-1,0),(-1,1,0),(0,1,-1),(0,-1,1),(1,0,-1),(-1,0,1)]
for N in map(int,sys.argv[2:]):
    S=Cs(tau,a,t); X=Hex(Hx(tau,t),tuple(int(round(N*v)) for v in a)); QQ=Theta(S,(-t+N*S.H,-t-N*S.H)); o=[]
    for k in ('0/.5','-.4/.4','0/.25'):
        xb,xw=D[k]; fb=np.round(N*np.array(xb)).astype(int); fb[2]=-fb[0]-fb[1]; fw=np.round(N*np.array(xw)).astype(int); fw[2]=-fw[0]-fw[1]; bs=[tuple(int(v) for v in fb+np.eye(3,dtype=int)[i]+np.array(e)) for i in range(3) for e in off]; ws=[tuple(int(v) for v in fw+np.array([0,-1,0])+np.array(e)) for e in off]; rq=[(b,j) for b in bs for j in range(len(ws))]; G=X.solve(ws,rq); acc=np.median(abs(G/rev(X).solve(ws,rq)-1)); R=[];y=[]; r2=[]
        for (b,j),g in zip(rq,G): T1,T2=pair(S,N,b,ws[j],QQ); z=2*(abs(T1)+abs(T2)); R.append([2*T1.real/z,-2*T1.imag/z,2*T2.real/z,-2*T2.imag/z]); y.append(g/z); r2.append(abs(T2/T1))
        R=np.array(R);y=np.array(y); c=np.linalg.lstsq(R,y,rcond=None)[0]; sg=np.sign(c[0]); e1=np.sqrt(((sg*y-R[:,0]-R[:,2])**2).mean()); o.append("%s: alpha %.3f%+.3fi beta %.3f%+.3fi |T2/T1| %.2f fit resid %.3f, err with 1,1: %.3f"%(k,*(sg*c),np.median(r2),np.sqrt(((R@c-y)**2).mean()),e1))
    print("RES tau",tau,"N",N,"solver %.0e"%acc," | ".join(o),flush=True)
