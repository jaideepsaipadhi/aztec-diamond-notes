# Is there a canonical separating level? Candidates: kappa1 = mean of F_x over O; kappa2 = mean of the values of F_x at the six zeros of F.
from hex_order import *
import numpy as np
for tau in (.3,.5,.8):
    for a in ((1,1,1),(1,1,.8),(1,.8,.7),(1,.9,.85),(1,1.1,.9),(1,.6,.6)):
        P=[E2(p,tau) for p in ang]; Q=[E2(p+1,tau) for p in ang]; F=sum(s*ai*(p-q) for ai,p,q,s in zip(a,P,Q,(1,-1,1)))
        if int((np.sign(F)!=np.sign(np.roll(F,1))).sum())!=6: continue
        L=[E(p,tau) for p in ang]; l1=L[0]-L[2]; l2=L[1]-L[2]; z=np.where(np.sign(F)!=np.sign(np.roll(F,1)))[0]
        g=np.linspace(-2*max(a),2*max(a),70); f1=f2=0; cnt=0
        for x in g:
            for y in g:
                G=F+x*l1+y*l2; d=np.roll(G,-1)-G; up=(np.roll(d,1)>0)&(d<=0); dn=(np.roll(d,1)<0)&(d>=0)
                if up.sum()!=3 or dn.sum()!=3: continue
                cnt+=1; lo,hi=G[dn].max(),G[up].min()
                k1=G.mean(); k2=G[z].mean(); f1+=not(lo<k1<hi); f2+=not(lo<k2<hi)
        print("tau",tau,"a",a,"gas points",cnt,"| mean of F_x fails",f1,"| mean at zeros of F fails",f2)
