import numpy as np
from fock import *
src=open('sec8.py').read(); base=src[:src.index("if __name__")].replace("np.exp(l*si)","np.exp(-l*si)"); g={}; exec(base,g); build=g['build']
for l in (.3,.7,.4j):
    for n in (4,6,8,10,12,14):
        K0,Kl,P,W,B=build(n,l); E=Kl@P-np.eye(len(W)); w=np.array(list(W)); ax=w[:,0]==n; J=w[ax][:,1]; A=abs(E[ax][:,ax]); up=J>n+.5
        # rows whose two right-hand edges lie on different sides of the end of the twist
        mixed=np.array([(2*j+1)/2>=n+.5 and (2*j-1)/2<n+.5 for j in J]); clean=~mixed; uu=A[up&clean][:,up].max(); dd=A[~up&clean][:,~up].max(); m=A[mixed]; dist=abs(J-J[mixed][0]) if mixed.any() else None
        prof=' '.join('%.0e'%m[0][dist==k].max() for k in range(0,8,2) if (dist==k).any()) if mixed.any() else '-'
        c=A[clean][:, :]; cross=np.where(up[clean][:,None]!=up[None,:],c,0); D=abs(J[clean][:,None]-J[None,:]); cr=' '.join('%.0e'%cross[D==k].max() for k in (2,4,6,8) if (D==k).any())
        print("l",l,"n",n,"clean same side: %.1e %.1e (x e^{2Mn}: %.3f %.3f)"%(uu,dd,uu*np.exp(.17329*n),dd*np.exp(.17329*n)),"| across f by distance 2,4,6,8:",cr,"| row at f by distance:",prof,"| max row sum %.3f"%A.sum(1).max(),flush=True)
