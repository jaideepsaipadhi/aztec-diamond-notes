"""Junctions (x,y,z) and mirror (y,x,z). usage: tau a1,a2,a3 ... ; L=.7; prints the best error for lam=1 and lam=e^L on both sides (orientation +1)"""
import sys
from twist3 import *
tau=float(sys.argv[1]); L=.7; lam={"1":1.,"e^L":np.exp(L)}
for A in sys.argv[2:]:
    a=tuple(int(x) for x in A.split(',')); N=a[0]; J=[tuple(int(round(N*v)) for v in p) for p in ((.6,-.6),(.6,-.4),(.6,-.25),(.5,-.15),(.75,-.4))]; J=[(x,y,-x-y) for x,y in J]; out={1:[],-1:[]}
    for x,y,z in J:
        for s in (1,-1):
            f=(x,y,z) if s>0 else (y,x,z); o=run(tau,a,f,L,lam,oris=(1,-1),R=3); out[s].append((min(o["1",1][0],o["1",-1][0]),min(o["e^L",1][0],o["e^L",-1][0]),f))
    p=min(out[1]); m=min(out[-1],key=lambda v:v[1]); print("RES tau",tau,"a",a,"F(th) %.1f"%crit(a,tau)[1],"| side +: lam=1 %.0e at %s (all %s), lam=e^L best %.0e"%(p[0],p[2]," ".join("%.0e"%v[0] for v in out[1]),min(v[1] for v in out[1])),"| side -: lam=e^L %.0e at %s (all %s), lam=1 best %.0e"%(m[1],m[2]," ".join("%.0e"%v[1] for v in out[-1]),min(v[0] for v in out[-1])),flush=True)
