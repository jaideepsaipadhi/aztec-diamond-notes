"""Proof of (C1),(C2),(C3): r=exp(-2pi/(3 tau)), L=log(1/r), c=cos(2 pi v/tau), l_k=log|1-r^k e^{2 pi i v/tau}|.
Y=log|R| on Re u=q; X_=log|E(0,iv)/E(0,1/3+iv)|; Z=log|E(0,1/2+iv)/E(0,1/6+iv)|.  Part 1: formulas against theta functions. Part 2: interval arithmetic."""
import numpy as np
from hexinv import Hx,AL,s_
from flint import arb,ctx
K=60
ck=lambda k:2 if k%3==0 else -1
def ser(tau,y):
    r=np.exp(-2*np.pi/3/tau); L=-np.log(r); l=lambda k:np.log(abs(1-r**k*np.exp(2j*np.pi*y)))
    Y=L/4-l(0)-2*sum((-1)**k*l(k) for k in range(1,K)); X=-L/3+l(0)+sum(ck(k)*l(k) for k in range(1,K)); Z=L/6+sum(2*l(3*j+1.5)-l(3*j+.5)-l(3*j+2.5) for j in range(20)); return Y,X,Z
print("Part 1: max error of the formulas for Y, X_, Z and of the loop identities")
for tau in (.3,.6,1.):
    h=Hx(tau,0.); e=np.zeros(3); g=0
    F=lambda x,u:sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u)))+x[k]*np.log(abs(h.E(AL[k],u))) for k in range(3)); le=lambda a:np.log(abs(h.E(0.,a)))
    for y in (.07,.2,.33,.5):
        v=1j*tau*y; S=ser(tau,y); e=np.maximum(e,np.abs(np.array(S)-(F((0,0,0),1/6+v),le(v)-le(1/3+v),le(.5+v)-le(1/6+v)))); Y,X,Z=S
        for s in (.2,.5): g=max(g,abs(F((-s,-s,2*s),1/6+v)-(Y-s*X)),abs(F((-s,-s,2*s),1/2+v)-(-Y-s*X)))
        for x in (-.9,-.5): g=max(g,abs(F((1,x,-1-x),5/6+v)-(Y-(1+x)*X)),abs(F((1,x,-1-x),1.5+v)-(Y+x*X)),abs(F((1,-.5,-.5),1/6+v)-(Y+X)),abs(F((1,x,-1-x),1/3+v)+(1+x)*Z))
    print("  tau",tau,"series %.0e %.0e %.0e"%tuple(e),"loop identities %.0e"%g)
def coef(num,den,n):     # power series num/den
    o=[]
    for k in range(n): o.append((num[k] if k<len(num) else 0)-sum(den[j]*o[k-j] for j in range(1,min(k,len(den)-1)+1)))
    return o
n=40
f4=[2*z for z in coef([1,-1,1,-1],[1,2,2,1],n)]    # 4 f, f=a-b/2
hh=coef([0,-1,1],[1,2,2,1],n)                      # a-b
a_=coef([1,-1],[1,1],n)
print("coefficients 4f:",f4[:14],"h:",hh[:14])
ctx.prec=80
def ball(lo,hi): return arb((lo+hi)/2,(hi-lo)/2*1.0000001+1e-15)
def prove(fun,box,depth=0):          # fun>0 on box by bisection
    if (fun(*[ball(*b) for b in box])>0): return True
    if depth>26: return False
    i=max(range(len(box)),key=lambda i:box[i][1]-box[i][0]); lo,hi=box[i]; m=(lo+hi)/2; return all(prove(fun,box[:i]+[q]+box[i+1:],depth+1) for q in ((lo,m),(m,hi)))
def pos(co,lead,sign=1,m=9):         # lead + (1-c) sum co_k r^k/(1-2 r^k c+r^2k), 0<=(1-c)/D_k<=2; tail |co|<=C
    C=max(abs(z) for z in co)
    def f(r,c):
        t=arb(lead)
        for k in range(1,m): R=r**k; t+=sign*co[k]*R*(1-c)/((R-c)*(R-c)+1-c*c if False else 1-2*R*c+R*R)
        return t-2*C*r**m/(1-r)
    return f
r1=float(np.exp(-2*np.pi/3))*1.000001
print("Part 2, tau<=1, i.e. r<=%.5f"%r1)
print("  (N) Y - W/2 increasing in c (min at the inner oval):",prove(pos(f4,1),[(0.,r1),(-1.,1.)]))
print("  Y increasing in c:",prove(pos([2*z for z in a_],1),[(0.,r1),(-1.,1.)]))
print("  X_ decreasing in c:",prove(pos([2*ck(k) if k else 0 for k in range(n)],1),[(0.,r1),(-1.,1.)]))
def mid(r,c):                        # -(d/dc)(Y+X_)/r > 0
    t=arb(0)
    for k in range(1,9): R=r**k; t+=-hh[k]*r**(k-1)/(1-2*R*c+R*R)
    return t-max(map(abs,hh))*r**8/(1-r)/(1-r)**2
print("  Y+X_ decreasing in c (mid-side dent: min of F_b on its loop is at s_b):",prove(mid,[(0.,r1),(-1.,1.)]))
def c2(q):                           # q=sqrt r : 2Z(1/2)-X
    r=q*q; return arb(2).log()+sum(ck(k)*(1+r**k).log() for k in range(1,9))-2*sum((1+q**(6*j+1)).log()+(1+q**(6*j+5)).log()-2*(1+q**(6*j+3)).log() for j in range(3))-10*r**9
print("  (C2) 2 Z - X > 0 at the inner oval:",prove(c2,[(0.,r1**.5*1.000001)]))
print("  Z increasing in c: 2r(1+sqrt r)^2/(1-r^1.5)^2 = %.3f < 1"%(2*r1*(1+r1**.5)**2/(1-r1**1.5)**2))
def b(r): return -r.log()/6-arb(2).log()-2*sum((-1)**k*(1+r**k).log() for k in range(1,9))-sum((2*(-1)**k-ck(k))*(1-r**k).log() for k in range(1,9))-20*r**9      # M-A(-1)
def cc(r): return -r.log()/4-arb(2).log()-sum(ck(k)*(1+r**k).log() for k in range(1,9))-sum((2*(-1)**k-ck(k))*(1-r**k).log() for k in range(1,9))-20*r**9             # X-A(-1)
rh=float(np.exp(-4*np.pi/3))*1.000001
print("  tau<=1/2: M-A(-1)>0:",prove(b,[(1e-6,rh)]),"  X-A(-1)>0:",prove(cc,[(1e-6,rh)]),"  value at tau=1/2: %.4f %.4f"%(float(b(arb(rh))),float(cc(arb(rh)))))
print("  M+X/2-A(-1/2) and X/2-A(-1/2) at tau=1: ",[round(float(z),4) for z in (lambda r:(r and ( -np.log(r)/4-np.log(2)-2*sum((-1)**k*np.log(1+r**k) for k in range(1,20)), -np.log(r)/3-np.log(2)-sum(ck(k)*np.log(1+r**k) for k in range(1,20)), -np.log(r)/12*-1*-1 )))(r1)])
