# Conjecture (class, regular hexagon, notch of depth d, top k ends raised): de = d*( u(s(eta))/2 - 5/12 ), eta = 1-k/N, mod 1
import json
from notchpt import s_of
from kcurve import data
w=lambda x:(x+.5)%1-.5
P={}
for W,p in (('kc_4.0',(4,.5)),('hexw4',(2,.7))):
    t=data(*p)['tau'].imag
    for d in (1,2,3):
        for k in (12,30,54,78,96): P[f"{W} N108 k{k} d{d}"]=round(w(d*(s_of(1-k/108,t)[0]/2-5/12)),6)
json.dump(P,open('prereg_notch.json','w'),indent=1)
