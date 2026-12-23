"""Zero-parameter prediction for any centred shape beyond the threshold: Q, H, position x* of gas centre 1 (maximises the gap lower max - higher min of F_x on oval 1) and the gap."""
import json,sys
from genus2 import *
from scipy.optimize import minimize
def full(tau,a):
    g=G2(tau); S=g.solve(a); cs=sorted({(o[0][1],o[0][2]) for o in S}); P=S[0][1]; C=a[2]/g.res(P)[2]; q=g.Q(P)[0][4]; r=P[0].real+.21; v=np.linspace(0,tau/2,4001); z=g.h(r+1j*v,P); sg=np.sign(z[0].real); H=C*sg*np.imag(1j*np.trapezoid(z,v))/np.pi
    # F on oval 1 (the one reached from the line r with this sign): integrate h along the oval, constant from the vertical line is Re int
    x=np.linspace(0,1,1201)+r; y=g.h(x+1j*tau/2,P)
    y=y*(z[-1]*sg/y[0]); F0=C*np.real(np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2)*(x[1]-x[0])])); le=np.array([np.log(abs(g.t1(x+1j*tau/2-al))) for al in AL])
    def gap(p):
        X=np.array([p[0],p[1],-p[0]-p[1]]); F=(F0+X@le)[:-1]; mx=F[(F>np.roll(F,1))&(F>=np.roll(F,-1))]; mn=F[(F<np.roll(F,1))&(F<=np.roll(F,-1))]; return (np.sort(mx)[0]-np.sort(mn)[-1]) if len(mx)==2 else -1.-.0*abs(X).sum()
    best=(-9,None); L=np.linspace(-1,1,41)
    for p in L:
        for s in L:
            X=np.array([p*a[0],s*a[1],-p*a[0]-s*a[1]]); 
            if abs(X[2])<a[2]: v_=gap(X); best=max(best,(v_,tuple(X)))
    o=minimize(lambda p:-gap(p),best[1][:2],method='Nelder-Mead',options=dict(xatol=1e-4,fatol=1e-6)); X=np.array([o.x[0],o.x[1],-o.x.sum()]); return dict(c0=cs,q=q,s=2*np.pi/tau,H=H,x=X.tolist(),gap=-o.fun,closed=float(abs(F0[-1])))
if __name__=='__main__':
    for tau,sd in ((.5,(1,1,2)),(.65,(1,1,2)),(.5,(1,1,1.75)),(.5,(1,1.5,2.5)),(.4,(1,1.5,2.5)),(.4,(1,2,2.5)),(.4,(1,2,3))):
        a=((sd[1]+sd[2])/2,(sd[0]+sd[2])/2,(sd[0]+sd[1])/2); r=full(tau,a); print("RES tau",tau,"sides",sd,"c0",[tuple(round(float(v),4) for v in c) for c in r['c0']],"Q11-Q12 %.4f H %.5f gas centre x=%s gap %.4f closed %.0e"%(r['q'],r['H'],np.round(r['x'],3),r['gap'],r['closed']),flush=True)
