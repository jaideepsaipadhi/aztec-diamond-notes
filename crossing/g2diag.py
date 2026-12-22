import numpy as np,pickle
from g2test import *
f=F2(**PAR,L=6); kf=Kf(f); n=3; M,W,B=fock.K(kf,n); I=np.linalg.inv(M.toarray()); ANG=f.ang; m=48; phs=np.exp(2j*np.pi*(np.arange(m)+.5)/m)
def Ac(x): return np.array([np.sum(np.log((x-q[:,1])/(x-q[:,0])))/(2j*np.pi) for q in f.cos])     # complex Abel map
def thc(v): return (f.w*np.exp(2j*np.pi*f.k@v)).sum()
def circ(c,r): return c+r*phs, r*phs/m
def Aloc(pts,c):   # continuous branch near real centre c
    a0=f.A(c); return [a0+np.array([np.sum(np.log((x-q[:,1])/(c-q[:,1])*(c-q[:,0])/(x-q[:,0])))/(2j*np.pi) for q in f.cos]) for x in pts]
z=-f.t+n*(f.Aab[2]-f.Aab[1]); Z,dZ=circ(f.a,.05); H,dH=circ(f.b,.05); AZ,AH=Aloc(Z,f.a),Aloc(H,f.b)
E1={(q,k):f.E(ANG[q],p) for q in range(4) for k,p in (('z',Z),('h',H))}; EZH=np.array([f.E(x,H) for x in Z]); T=np.array([[thc(z+h-x) for h in AH] for x in AZ])/thc(z)
err=0; cnt=0
for b in []:
    for w in list(W)[::3]:
        eb,ew=f.ex(*b,n),f.ex(*w,n); u=T/EZH*np.array([thc(f.t+h+f.d(*w)) for h in AH])[None,:]*np.array([thc(-f.t+x-f.d(*b)) for x in AZ])[:,None]
        for q in range(4): u=u*E1[q,'h'][None,:]**ew[q]/E1[q,'z'][:,None]**eb[q]
        v=-(u*dZ[:,None]*dH[None,:]).sum()
        if ew[0]<eb[0] and ew[1]<eb[1]:
            g=np.array([thc(f.t+x+f.d(*w))*thc(-f.t+x-f.d(*b)) for x in AZ])
            for q in range(4): g=g*E1[q,'z']**float(ew[q]-eb[q])
            v-=(g*dZ).sum()
        cnt+=1; err=max(err,abs(v-I[B[b],W[w]]))
print("genus-2 kernel formula at n=3: pairs",cnt,"max abs error %.1e"%err,"(skipped) typical entry %.1e"%np.median(abs(I)))
# partition function theorem, from saved data
V=pickle.load(open('g2data.pkl','rb')); f=F2(**PAR,L=LV); ctx.prec=200
for i,(p,r) in enumerate(D[1:],1):
    o=[]
    for n in (32,48,64,80,96):
        b=(round(2*n*p)-1,2*n+1); w=(0,round(2*n*(1-r))); eb,ew=f.ex(*b,n),f.ex(*w,n); th=lambda q:np.tan(np.pi*q)
        from scipy.optimize import minimize_scalar
        Fb=lambda x:float(f.lam([-e for e in eb],np.array([x]))[0]); Fw=lambda x:float(f.lam(ew,np.array([x]))[0]); sb0,sw0=crit(f,p,r)
        def gmin(F,lo,hi):
            u=arc(lo,hi,4001); v=F(u); c=u[v.argmin()]
            for w_ in (2e-3,2e-5): u=np.linspace(c-w_*(1+c*c),c+w_*(1+c*c),801); c=u[F(u).argmin()]
            return c
        no=lambda e,u: f.lam(e,u)-sum(e)*.5*np.log(1+np.asarray(u)**2)      # coordinate-free normalisation
        sb=gmin(lambda u:no([-e for e in eb],u),f.a,f.g); sw=gmin(lambda u:no(ew,u),f.b2,f.b); Nb=lambda x:float(no([-e for e in eb],np.array([x]))[0]); Nw=lambda x:float(no(ew,np.array([x]))[0])
        h=1e-3; d2=lambda F,x:(F(x+h)-2*F(x)+F(x-h))/h**2; z=-f.t+n*(f.Aab[2]-f.Aab[1])
        P=f.th(z+f.A(sw)-f.A(sb))/(f.th(z)*f.Er(sb,sw))*f.th(f.t+f.A(sw)+f.d(*w))*f.th(-f.t+f.A(sb)-f.d(*b))/(2*np.pi*np.sqrt(abs(d2(Nb,sb)*d2(Nw,sw))))
        K0=arb(V[n,(0,0)][i][0]); o.append(float(abs(K0)/arb(Fb(sb)+Fw(sw)).exp())/abs(P))
    print("  theta(z')/theta(z) at these n:",' '.join('%.3f'%(f.th(-f.t+n*(f.Aab[2]-f.Aab[1])+f.A(sw)-f.A(sb))/f.th(-f.t+n*(f.Aab[2]-f.Aab[1]))) for n in (32,48,64,80,96))); print("p,r",p,r,"s_b %.4f s_w %.4f"%(sb,sw),"exact/predicted partition ratio, n=32,48,64,80,96:",' '.join('%.3f'%x for x in o))
