import numpy as np
from fock import *
from hx import lam
src=open('sec8.py').read(); base=src[:src.index("if __name__")].replace("np.exp(l*si)","np.exp(-l*si)"); g={}; exec(base,g); build=g['build']; f=g['f']
M_=.17329/2
for p,r in ((1/4,3/4),(3/4,3/4),(3/4,1/4),(1/4,1/4)):
    u=np.linspace(1e-4,.5-1e-4,8001); cb=lam(f,(p,0,1-p,-1))(u).max(); u=np.linspace(-.25+1e-4,.25-1e-4,8001); cw=lam(f,(0,-r,1,-(1-r)))(u).min(); o=[]
    for n in (4,8,12,16):
        K0,Kl,P,W,B=build(n,.3,N=80); E=Kl@P-np.eye(len(W)); w=np.array(list(W)); ax=np.nonzero(w[:,0]==n)[0]; b=B[round(2*n*p)-1,2*n+1]; k=W[0,round(2*n*(1-r))]
        G=np.linalg.inv(Kl)[b,k]; o.append((abs(P[b,ax]).max()*np.exp(n*(M_+cb)),abs(E[ax,k]).max()*np.exp(-n*(cw-M_)),abs(G/P[b,k]-1)))
    print("p,r",p,r,"P(b,axis)e^{n(M+c_b)}:",' '.join('%.3f'%x[0] for x in o),"| E(axis,w)e^{-n(c_w-M)}:",' '.join('%.3f'%x[1] for x in o),"| |K_l^-1(b,w)/P(b,w)-1|:",' '.join('%.0e'%x[2] for x in o),flush=True)
