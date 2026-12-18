"""Fit-free absolute prediction of BN's shift at n=96 (N=16) for the genus-2 model:
e = N V + Δ − u(D_w00) + u(q0,1) − u(p0,k),  base p∞,1,  Δ = −K (Fay), labels from bn_K's block structure:
p∞,1 = tentacle 8 (z = Πα_0/Πβ_0), q0,1 = tentacle 0 (w = Πγ_{.,0}/Πα_{.,0}), p0,k = tentacle 3 (|z| = Πγ_1)."""
import numpy as np, pickle
d=pickle.load(open('abs_curve.pkl','rb')); L=d['L']; myu=lambda e:(-L@e); E=lambda *k: sum(np.eye(10)[i] for i in k)
V=myu(2*E(9,0,1)-3*E(2,3))
uD=np.array([0.01133,0.32755])+np.array([0.96061,0.9089])
K=np.array([0.55314,0.15033])
e=(16*V-K-uD+myu(E(0)-E(3)))%1
print("predicted e(96) =",e.round(4),"   measured from exact facet means:",(0.3945,0.7796))
