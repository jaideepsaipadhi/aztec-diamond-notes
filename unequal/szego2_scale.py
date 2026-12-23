"""Gauge-invariant size and error of the genus 2 approximate inverse. For points x,y with adjacent pairs (b_x,w_x),(b_y,w_y):
size(x,y)^2 = |G(b_x,w_y)G(b_y,w_x)|/|G(b_x,w_x)G(b_y,w_y)|,  err(x,y)^2 = |D(b_x,w_y)D(b_y,w_x)|/|G(b_x,w_x)G(b_y,w_y)|, D=P-G.
Also: precision (change of contour radius), and the error with the three other half-integer shifts of z."""
from szego2 import *
from g2pred import full
tau=float(sys.argv[1]); a=(1.5,1.5,1.); xs=np.array({.4:(1.21,-1.21,0.),.5:(1.192,-1.192,0.)}[tau]) # gas centre (g2pred)
Y={'gas+':1.*xs,'gas-':-1.*xs,'liq A':np.array([-.5,-.5,1.])*.75,'liq B':np.array([.55,-.35,-.2]),'liq C':np.array([-.2,.6,-.4]),'centre':np.array([0.,0,0])}
nm=list(Y)
for N in map(int,sys.argv[2:]):
    acc={}
    for t in (.1,.35):
        S=Sz(tau,a,t); A=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A); pt=[]
        for n in nm: f=np.round(N*Y[n]).astype(int); f[2]=-f[0]-f[1]; pt.append(f)
        W=[tuple(int(v) for v in f+np.array([0,-1,0])) for f in pt]; B=[tuple(int(v) for v in f+np.array([1,0,0])) for f in pt]; G=X.solve(W,[(b,k) for b in B for k in range(len(W))]).reshape(len(B),len(W)); z=np.array([-t+N*S.H,-t-N*S.H]); P=S.approx(N,B,W,z); P2=S.approx(N,B,W,z,rad=.105); D=abs(P-G); g=np.sqrt(np.outer(np.diag(abs(G)),np.diag(abs(G))))
        inv=lambda Z:np.sqrt(abs(Z)*abs(Z.T))/g; o=[inv(G),inv(D),inv(P-P2)]
        for k,v in enumerate(o): acc.setdefault(k,[]).append(v)
        alt=[np.median(inv(S.approx(N,B,W,z+np.array(sh))-G)) for sh in ((.5,0),(0,.5),(.5,.5))]; acc.setdefault(3,[]).append(alt)
    m=[np.sqrt(np.mean(np.array(acc[k])**2,axis=0)) for k in range(3)]; print("RES N",N,"precision %.0e"%m[2].max(),"median error, other shifts",["%.0e"%v for v in np.mean(acc[3],axis=0)])
    print("RES   error  "+" | ".join("%s: "%n+" ".join("%.0e"%v for v in row) for n,row in zip(nm,m[1])))
    print("RES   size   "+" | ".join("%s: "%n+" ".join("%.0e"%v for v in row) for n,row in zip(nm,m[0])),flush=True)
