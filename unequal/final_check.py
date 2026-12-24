# End-to-end check of the shuffling theorem in all four classes of n mod 4 and off the two-periodic points: mean of the averaged height against sum over L_n of exp(-(pi/b)(k+t)^2),
# and the generating function at +-l: odd part of log E e^{l h} - prediction must vanish (the even part is the variance of the window average).
from aztec_macro import *
def lat(n): return np.arange(-60,61)+(0 if n%4 in (1,2) else .5)
def lg(n,b,t,l): k=lat(n); e=l*k-math.pi/b*(k+t)**2; m=e.max(); return m+math.log(np.exp(e-m).sum())
b=.3
for n in (28,29,30,31):
    for t in (.1,.25):
        u=run(n,0,b,4,[],uniform=True)[0]; L=[8.,-8.,16.,-16.]; m,G,ok=run(n,t,b,4,L); k=lat(n); w=np.exp(-math.pi/b*(k+t)**2); c=t-sfun(t,b); r=[G[i]-L[i]*(u+c)-(lg(n,b,t,L[i])-lg(n,b,t,0)) for i in range(4)]
        w2=np.exp(-math.pi/b*(k+t+.001)**2)
        print("n",n,"t",t,"signs ok",ok,"| mean error %.1e (a shift by .001 would give %.1e)"%(m-u-c-(k*w).sum()/w.sum(),(k*w2).sum()/w2.sum()-(k*w).sum()/w.sum()),"| l=8,16 (heights %.1f,%.1f): odd part %.1e %.1e, even part %.4f %.4f"%(8*b/2/math.pi,16*b/2/math.pi,(r[0]-r[1])/2,(r[2]-r[3])/2,(r[0]+r[1])/2,(r[2]+r[3])/2),flush=True)
