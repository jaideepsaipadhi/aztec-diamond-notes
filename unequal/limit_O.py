import numpy as np, sys
u=np.linspace(0,2,4001)[:-1]
def check(e,u0,R=3.5,M=200):
    F=np.sin(3*np.pi*u)+e*np.cos(np.pi*(u-u0)); C=np.cos(2*np.pi*u); S=np.sin(2*np.pi*u)
    worst=9;bad=0;cnt=0
    for x in np.linspace(-R,R,M):
        for y in np.linspace(-R,R,M):
            G=F+x*C+y*S; d=np.roll(G,-1)-G; up=(np.roll(d,1)>0)&(d<=0); dn=(np.roll(d,1)<0)&(d>=0)
            if up.sum()==3 and dn.sum()==3:
                cnt+=1; m=G[up].min()-G[dn].max(); worst=min(worst,m); bad+=m<0
    return cnt,worst,bad
for e,u0 in ((0,0),(2.0,1/6),(2.9,1/6),(2.99,1/6),(1.1,0)):
    print(e,round(u0,4),check(e,u0))
