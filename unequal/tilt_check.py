"""Ingredients of TILT.md. (1) sign of the action on the loops for every point of the axis x=y=s in (-1/2,1/2); (2) periodicity of the weights under urban renewal; (3) allowed lam."""
import sys,math,numpy as np; sys.path.insert(0,'../code')
def lE(u,b): q=math.exp(-math.pi*b); return np.log(abs(sum(2*(-1)**m*q**((m+.5)**2)*np.sin((2*m+1)*np.pi*u) for m in range(14))))
AL=(0,.25,.5,.75); C0=(-.5,.5,-.5,.5)
def F(u,x,y,b): cx=(.5,.5,-.5,-.5); cy=(-.5,.5,.5,-.5); return sum((C0[j]-x*cx[j]-y*cy[j])*lE(u-AL[j],b) for j in range(4))
for b in (.3,.4,.5,.8):
    v=(np.arange(400)+.5)/400*b*1j; S=np.linspace(-.499,.499,81); hi=[];lo=[]
    for s in S:
        hi.append(min(F(0+v,s,s,b).min(),F(.5+v,s,s,b).min())); side=.75 if s>=0 else .25; lo.append(F(side+v,s,s,b).max())
    other=max(F((.25 if s>=0 else .75)+v,s,s,b).max() for s in S)
    print("(1) b %.1f: min over the axis on Re=0,1/2: %.4f; max on the loop used (3/4 above, 1/4 below): %.4f; [the loop NOT used: %.3f]; 1/sinh(2 pi b)=%.4f"%(b,min(hi),max(lo),other,1/math.sinh(2*math.pi*b)))
from gpu_shuffle import creation_probabilities
from aztec_macro import T4
for t in (0.,.1,.23):
    b=.4; WU=[[1/(T4(x,y,t,b)*T4(x,y-1,t,b)) for y in range(4)] for x in range(4)]; WV=[[1/(T4(x,y,t,b)*T4(x-1,y,t,b)) for y in range(4)] for x in range(4)]; P=creation_probabilities(40,WU,WV)
    print("(2) t %.2f: |p_m - p_(m-j)| for m=20..40: j=1..6:"%t," ".join("%.1e"%max(abs(P[m]-P[m-j]).max() for m in range(20,41)) for j in (1,2,3,4,5,6)))
