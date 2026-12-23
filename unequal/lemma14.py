"""Check of the steps of Lemma 14. Random points p of the gas region (6 critical points on O). If some maximum a is below some minimum b' at p:
(i) {F_p < c}, V_a < c < V_b', is one arc; (ii) its length L(c) never passes 1 between the two levels (short or long).
Control: shapes past the threshold (two sign changes), where (ii) should fail somewhere."""
import sys; from onegas_weight import *
rng=np.random.default_rng(11)
def crits(f): mx=np.where((f>np.roll(f,1))&(f>=np.roll(f,-1)))[0]; mn=np.where((f<np.roll(f,1))&(f<=np.roll(f,-1)))[0]; return mx,mn
def test(a,tau,m=6000):
    F,l,D=tab(a,tau,2400); n=len(F); sc=int(((F>0)!=(np.roll(F,1)>0)).sum()); st=dict(gas=0,inv=0,notarc=0,mixed=0,short=0,long=0); r=.9*max(a)
    for _ in range(m):
        x=rng.uniform(-r,r,2); f=F+x[0]*(l[0]-l[2])+x[1]*(l[1]-l[2]); mx,mn=crits(f)
        if len(mx)!=3: continue
        st['gas']+=1; lo,hi=f[mx].min(),f[mn].max()
        if hi-lo<1e-3: continue
        st['inv']+=1; L=[]
        for c in (lo+1e-4*(hi-lo)+1e-9,.5*(lo+hi),hi-1e-4*(hi-lo)-1e-9): s=f<c; st['notarc']+=int((s!=np.roll(s,1)).sum()!=2); L.append(s.sum()*2/n)
        k='short' if L[2]<1 else 'long' if L[0]>1 else 'mixed'; st[k]+=1
    return sc,st
for tau,a in ((.3,(1,1,1)),(.3,(1,1,.78)),(.3,(1,.8,.7)),(.3,(1,.9,.8)),(.6,(1,.95,.88)),(.6,(1,1,.9)),(.9,(1,.98,.96)),(.3,(1,1,.74)),(.6,(1,.9,.8)),(.3,(1,.8,.62))): print("tau",tau,"a",a,"sign changes %d"%test(a,tau,1)[0],test(a,tau)[1],flush=True)
