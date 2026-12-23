from centre6 import *
from hexdd import Hex as HH
def rev(X):
    n=len(X.W); Y=HH.__new__(HH); Y.__dict__.update(X.__dict__); Y.r=n-1-X.r; Y.c=n-1-X.c; Y.iw={k:n-1-v for k,v in X.iw.items()}; Y.ib={k:n-1-v for k,v in X.ib.items()}; return Y
if __name__=='__main__':
  tau=.4
  for t in (.1,.35):
    for N in (16,24,32,40,48):
      S=Cs(tau,a,t); A_=tuple(int(round(N*v)) for v in a); X=Hex(Hx(tau,t),A_); QQ=Theta(S,(-t+N*S.H,-t-N*S.H)); o=[]
      for k in ('0/.5','-.2/.2'):
          xb,xw=D[k]; fb=np.round(N*np.array(xb)).astype(int); fb[2]=-fb[0]-fb[1]; fw=np.round(N*np.array(xw)).astype(int); fw[2]=-fw[0]-fw[1]; bs=[tuple(int(v) for v in fb+np.eye(3,dtype=int)[i]+s_*np.array(e)) for i in range(3) for s_,e in ((0,(1,-1,0)),(1,(1,-1,0)),(1,(0,1,-1)))]; w=tuple(int(v) for v in fw+np.array([0,-1,0])); G=X.solve([w],[(b,0) for b in bs]); G2=rev(X).solve([w],[(b,0) for b in bs]); R=[];y=[]
          for b,g in zip(bs,G): T1,T2=pair(S,N,b,w,QQ); z=2*(abs(T1)+abs(T2)); R.append([2*T1.real/z,-2*T1.imag/z,2*T2.real/z,-2*T2.imag/z]); y.append(g/z)
          c,res,_,_=np.linalg.lstsq(np.array(R),np.array(y),rcond=None); o.append("%s: solver %.0e; G ~ (%.2f%+.2fi)T1 + (%.2f%+.2fi)T2, resid %.3f"%(k,abs(G/G2-1).max(),*c,np.sqrt(((np.array(R)@c-y)**2).mean())))
      print("RES t",t,"N",N," | ".join(o),flush=True)
  
