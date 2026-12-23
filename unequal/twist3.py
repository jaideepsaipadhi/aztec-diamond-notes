"""Twisted, 60 digits. K_L = K with weight e^{L ori} from label 1 (whites) to label 3 (blacks), e^{-L ori} from 3 to 1; labels = argmin(n-anc), anc = junction + small offset.
Dressed chart formula with Th_L and jump factor lam; every block (i,j) may carry e^{L c}, c in {-1,0,1}. Column of the white (0,-1,0)."""
import sys,time
import dressed3 as Q3
from dressed3 import *
def run(tau,a,junc,L,lams,oris=(1,-1),w=(0,-1,0),t=.23,M=None,r=.07,n=72,shift=.15,R=4):
    M=M or max(48,3*max(a)+24); h=H(tau,t); La=arb(L); anc=np.array(junc)+np.array((.013,.021,-.034)); lab=lambda x:int(np.argmin(np.array(x)-anc)); zh=-h.t+sum((PP[k]-QQ[k])*a[k] for k in range(3))/2; zh-=round(float(zh)); d=lambda m:sum(A6[k]*int(m[k]) for k in range(3))
    g={}; X=Hex(Hx(tau,t),a); bs=[tuple(int(v) for v in b) for b in X.B if max(abs(np.array(b)-np.array(w)))<=R]; v0=X.v.copy(); lw=np.array([lab(x) for x in X.W]); lb=np.array([lab(x) for x in X.B])
    for ori in oris:
        f=np.zeros(len(v0)); f[(lw[X.r]==0)&(lb[X.c]==2)]=ori; f[(lw[X.r]==2)&(lb[X.c]==0)]=-ori; X.v=v0*np.exp(L*f); g[ori]=X.solve([w],[(b,0) for b in bs])
    ph=[arb(r)*(2*pi*I*(arb(2*k+1)/(2*M))).exp() for k in range(M)]; Rr=lambda u:np.prod([(h.Eh(A6[k],u)/h.Eh(A6[k]+1,u))**(int(s_[k])*int(a[k])) for k in range(3)])
    ThL=lambda v:sum(((La*k-2*pi*(k+v)**2/h.tau).exp() for k in range(-11,12)),acb(0)); Tz=ThL(zh); S0=lambda Z,E_:acb_mat(len(Z),len(E_),[ThL(zh+(e-z)/2)/Tz/h.Eh(z,e) for z in Z for e in E_])
    j=int(np.argmax(np.array(w)-anc)); Q=QQ[j]; Hs=[Q+p for p in ph]; mk=lambda us:[[h.E(A6[k],u) for k in range(3)] for u in us]; EH=mk(Hs); FW=acb_mat(M,1,[h.th(h.t+Hs[x]+d(w))*Rr(Hs[x])*np.prod([EH[x][k]**int(w[k]) for k in range(3)])*ph[x]/M for x in range(M)])
    th=arb(float(crit(a,tau)[0]+shift)); u=[th+I*h.tau*(arb(2*k+1)/(2*n)) for k in range(n)]; u1=[x+1 for x in u]; mu=[Rr(x+1)/Rr(x)*h.tau/(2*pi*n) for x in u]; Suu=S0(u,u1); SuH=S0(u,Hs)*FW; sol={}
    for nm,lam in lams.items(): v=acb_mat(n,n,[(1 if x==y else 0)+arb(lam)*Suu[x,y]*mu[y] for x in range(n) for y in range(n)]).solve(SuH); sol[nm]=acb_mat(n,1,[arb(lam)*mu[x]*v[x,0] for x in range(n)])
    out={}
    for i in range(3):
        rows=[k for k,b in enumerate(bs) if lab(b)==i]
        if not rows: continue
        if i==j: c0=Q+1; sgn=-1
        else:
            c0=PP[i]
            while float(c0)>float(Q)+1: c0-=2
            while float(c0)<float(Q)-1: c0+=2
            sgn=1 if float(c0)>float(Q) else -1
        Z=[c0+p for p in ph]; EZ=mk(Z); Ri=[1/Rr(z) for z in Z]; V0=S0(Z,Hs)*FW; SZ=S0(Z,u1); dw=d(w); one=[]; dbl=[]
        F=[]
        for k in rows:
            b=bs[k]; db=d(b); e=[w[m]-b[m] for m in range(3)]; q=[h.th(-h.t+z-db)*p/M for z,p in zip(Z,ph)]; F+= [q[x]*Ri[x]*np.prod([EZ[x][m]**(-int(b[m])) for m in range(3)]) for x in range(M)]
            one.append(sum((q[x]*h.th(h.t+Z[x]+dw)*np.prod([EZ[x][m]**int(e[m]) for m in range(3)]) for x in range(M)),acb(0)) if i!=j and e[i]<0 and e[j]<0 else acb(0))
        F=acb_mat(len(rows),M,F)
        for nm in lams:
            D=F*(V0-SZ*sol[nm]); D=np.array([float((sgn*(D[x,0]+one[x])).real) for x in range(len(rows))])
            for ori in oris: s=abs(g[ori]).max(); v,c=min((abs(D*np.exp(L*c)-g[ori][rows]).max()/s,c) for c in (-1,0,1)); o=out.setdefault((nm,ori),[0,{}]); o[0]=max(o[0],v); o[1][(i+1,j+1)]=c
    return out
if __name__=="__main__":
    L=.7; lams={"0":0.,"1":1.,"e^L":np.exp(L),"e^-L":np.exp(-L)}
    for spec in sys.argv[2:]:
        A,f=spec.split(':'); a=tuple(int(x) for x in A.split(',')); f=tuple(int(x) for x in f.split(',')); T0=time.time(); o=run(float(sys.argv[1]),a,f,L,lams); print("RES tau",sys.argv[1],"a",a,"twist at",f,"F(th) %.1f"%crit(a,float(sys.argv[1]))[1],"|"," ".join("%s/%+d: %.0e"%(k[0],k[1],v[0]) for k,v in o.items()),"| best",min((v[0],k,v[1]) for k,v in o.items()),"%.0fs"%(time.time()-T0),flush=True)
