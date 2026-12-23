"""Matching with the two-gas law: second derivative of -log weight(j): log(2 e1^2 |F''|) - (log G)''(j+1) ~ log(2 e1^2|F''|/j); two-gas: q/2, at j = 2H - 2*round(...) (distance of 2H from the one-gas value n)."""
import sys; sys.argv=['x']; import math,numpy as np
from g2pred import full; from pinch import T2
for tau,sd in ((.4,(12,12,20)),(.4,(12,12,24)),(.5,(20,20,34)),(.4,(24,24,56)),(.5,(40,40,80)),(.35,(17,23,33)),(.45,(12,18,24)),(.55,(21,29,37)),(.35,(12,16,22))):
    a=((sd[1]+sd[2])/2,(sd[0]+sd[2])/2,(sd[0]+sd[1])/2); w,th,F_,d2,e1=T2(a,tau); r=full(tau,a); j0=sorted(sd)[1]; j=2*r['H']-j0; C=math.log(2*e1**2*abs(d2)); print("RES tau",tau,sd,"j = 2H - middle side = %.3f"%j,"| q/2 = %.3f, log(2 e1^2|F''|/j) = %.3f"%(r['q']/2,C-math.log(j)))
