import numpy as np
from hx import *
rng=np.random.default_rng(7); n1=n2=f1=f2=ex=0; worst=9; w1=9
while n2<900:
    a=np.sort(rng.random(4)); a-=a[0]
    if min(np.diff(np.r_[a,1]))<.05: continue
    f=F(rng.uniform(.3,1.5),tuple(a),0.); p,r=rng.uniform(.03,.8,2)
    try: R=rate(f,p,r)
    except ValueError: continue
    if not(R['direct'] and 0<R['sb'] and R['sw']>f.a and R['sb']<f.b): continue
    n1+=1; f1+=R['H']<=0; w1=min(w1,R['H'])
    X,Y=rng.uniform(p+.02,1),rng.uniform(r+.02,1); o,rr=margin(f,p,r,[(X,Y)]); n2+=1; f2+=o[0,0]<=0; worst=min(worst,o[0,0]/rr); ex+=(min(o[0,1],o[0,2])<-1e-6)
print("crossed cases",n1,"H fails",f1,"min H",round(w1,3)); print("random X",n2,"H_X fails",f2,"min margin/r",round(worst,3),"cases where V1/V2 matter",ex)
