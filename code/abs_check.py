"""Genus-2 absolute prediction with the conventions calibrated on genus 1 (g1_t.py):
D from row deletion (w00), p∞,1 = up tentacle next to the NE corner, q0,1 = left tentacle next to the NW corner,
p0,k = down tentacle next to the SE corner, Re Δ = 1/2 per component, height sign +1."""
import numpy as np, pickle
d=pickle.load(open('abs_curve.pkl','rb')); L=d['L']; myu=lambda eps:(-L@eps); E=lambda *k: sum(np.eye(10)[i] for i in k)
V=myu(2*E(9,0,1)-3*E(2,3)); N=16
u8D=np.array([0.01133+0.96061,0.32755+0.9089]); d78=np.array([0.1073,0.3002]); u7D=u8D+2*d78
for Dl in ((.5,.5),(0,0),(.5,0),(0,.5)):
    e=(N*V+np.array(Dl)-u7D+myu(E(9)-E(3)))%1
    print("Δ=",Dl,"pred",e.round(4),"measured (0.3945,0.7796); swapped (0.7796,0.3945)")
d78=-L@(E(8)-E(7)); u7D=u8D+2*d78
print("\nvary labels on the multi-point sides, Δ=(½,½), D=row:")
for p in (7,8):
  for q in (9,0,1):
    for pk in (2,3):
        uD=u7D if p==7 else u8D
        e=(N*V+0.5-uD+myu(E(q)-E(pk)))%1
        m=np.array([0.3945,0.7796]); err=np.abs(((e-m)+.5)%1-.5); err2=np.abs(((e-m[::-1])+.5)%1-.5)
        print(p,q,pk,e.round(4),"err",err.round(4),"swapped err",err2.round(4))
