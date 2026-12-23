"""eigenvalues of M_L for random unequal shapes: any clearly non-real or negative one?"""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from positive import *
rng=np.random.default_rng(3); bad=0; tot=0; ex=[]
for _ in range(400):
    tau=rng.uniform(.25,.9); a=tuple(int(x) for x in rng.integers(3,16,3))
    if min(a[0]+a[1]-a[2],a[0]+a[2]-a[1],a[1]+a[2]-a[0])<=0: continue
    L=rng.uniform(-2,2); t=rng.uniform(0,1); th,F,*_=crit(a,tau)
    if not .5<th%2<7/6: continue
    m,G=M(tau,a,L,t=t,th=th); ev=np.linalg.eigvals(m); ev=ev[np.argsort(-abs(ev))]; top=ev[abs(ev)>1e-9*abs(ev[0])*max(1,abs(G).max()/abs(ev[0])*1e-3)][:4]; tot+=1
    if (abs(top.imag)>1e-6*abs(top)).any() or (top.real<0).any(): bad+=1; ex.append((round(tau,2),a,round(F,2),np.round(top,12)))
print("RES shapes",tot,"with a non-real or negative leading eigenvalue:",bad); [print(e) for e in ex[:6]]
