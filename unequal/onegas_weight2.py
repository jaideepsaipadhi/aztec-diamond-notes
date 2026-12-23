"""As onegas_weight.py, chords inside the gas region only (gas <=> 6 critical points of F_x on the oval, tested at 9 interior points of the chord)."""
import sys; from onegas_weight import *
def crit_count(F,l1,l2,X):   # X: (m,2)
    f=F[None]+X[:,:1]*l1[None]+X[:,1:]*l2[None]; return ((f>np.roll(f,1,1))&(f>=np.roll(f,-1,1))).sum(1)
def go(a,tau,rng):
    F,l,D=tab(a,tau); n=len(F); l1,l2=l[0]-l[2],l[1]-l[2]; F1,F2=D(F),D(D(F)); a1,a2,b1,b2=D(l1),D(l2),D(D(l1)),D(D(l2)); det=a1*b2-a2*b1; x=(-F1*b2+a2*F2)/det; y=(-a1*F2+b1*F1)/det; c=F+x*l1+y*l2; L=np.stack([l1,l2],1)[:n//2]; Z=np.stack([x,y],1); i=rng.integers(0,n,60000); j=rng.integers(0,n,60000); dx=Z[j]-Z[i]; keep=np.sqrt((dx**2).sum(1))>.03*max(a); i,j,dx=i[keep],j[keep],dx[keep]; r=c[j]-c[i]-(dx@L.T).max(1); o=np.argsort(-r/np.sqrt((dx**2).sum(1))); inside=[]; worst=None; cnt=0; tot=0
    for k0 in range(0,min(len(o),16000),1000):
        o_=o[k0:k0+1000]; s=np.linspace(.04,.96,9); pts=(Z[i[o_]][:,None]+s[None,:,None]*dx[o_][:,None]).reshape(-1,2); g=(crit_count(F,l1,l2,pts)==3).reshape(-1,9).all(1); tot+=len(o_); cnt+=g.sum()
        if g.any(): k=o_[np.argmax(g)]; worst=(r[k]/np.sqrt((dx[k]**2).sum()),np.sqrt((dx[k]**2).sum()),i[k]*2/n,j[k]*2/n); break
    return worst,tot,cnt,int(((F>0)!=(np.roll(F,1)>0)).sum())
if __name__=="__main__":
    rng=np.random.default_rng(1)
    for tau,shapes in ((.3,((1,1,1),(1,1,.8),(1,1,.765),(1,.9,.8),(1,.8,.7),(1,1,1.4),(1,1,1.6))),(.6,((1,1,1),(1,1,.9),(1,.95,.88))),(.9,((1,1,1),(1,.98,.96)))):
        for a in shapes: w,tot,cnt,sc=go(a,tau,rng); print("tau",tau,"a",a,"sign changes",sc,"| worst chord inside the gas: (c(y)-c(x)-d)/|x-y| = %.2e, length %.3f, th %.3f -> %.3f"%w if w else "none","| chords with larger values, all leaving G:",tot-1000,flush=True)
