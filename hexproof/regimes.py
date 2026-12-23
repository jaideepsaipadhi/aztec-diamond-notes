"""Adjacent sides n_1=N (black) and n_2=-N (white). Corrected rule: s_w < s_b (both near the corner) -> single integral survives, no shift; s_b < s_w -> it cancels, shift (s_w-s_b)/2.
P_l = double integral over straight vertical loops (zeta: V_{5/6}-V_{s_b}; eta: V_{s_w}-V_{-1/6}) + single integral if s_w<s_b; double precision with exponents pulled out. l=.8. Chart: b nearer to the corner than the middle of the side, same for w."""
import numpy as np
from hexinv import Hx,AL,s_
from dents_blind import saddle
class V:
    def __init__(s,tau,t,N,x,y,M):
        s.h=h=Hx(tau,t); r=lambda x:int(round(x*N)); s.N=N; s.b=(N,-N+r(x)+1,-r(x)); s.w=(N-1-r(y),-N,r(y)); s.sb,s.sw=saddle(tau,N,s.b,True),saddle(tau,N,s.w,False); s.iv=1j*tau*(np.arange(M)+.5)/M; s.dw=tau/M/(2*np.pi); s.z=-t+N/2; s.z-=round(s.z)
    def lg(s,u,n): return sum((n[k]+s_[k]*s.N)*np.log(s.h.Eh(AL[k],u))+(n[k]-s_[k]*s.N)*np.log(s.h.Eh(AL[k]+1,u)) for k in range(3))
    def P(s,l):
        h=s.h; d=lambda n:float(np.dot(n,AL)); Z=np.r_[s.sb+s.iv,5/6+s.iv]; Y=np.r_[s.sw+s.iv,-1/6+s.iv]; m=len(s.iv); sz=np.r_[-np.ones(m),np.ones(m)]; sy=-sz; a=-s.lg(Z,s.b); c=s.lg(Y,s.w); s.a0=-s.lg(np.array([s.sb+0j]),s.b).real[0]; s.c0=s.lg(np.array([s.sw+0j]),s.w).real[0]
        fz=np.exp(a-s.a0)*h.th(-h.t+Z-d(s.b))*sz*s.dw; fy=np.exp(c-s.c0)*h.th(h.t+Y+d(s.w))*sy*s.dw; S=h.Th(s.z+(Y[None,:]-Z[:,None])/2,l)/h.Th(s.z,l)/h.Eh(Z[:,None],Y[None,:]); D=fz@S@fy
        G=0
        if s.sw<s.sb:
            for x0,sg in ((2/3,1),((s.sw+s.sb)/2,-1)): u=x0+s.iv; G+=sg*(np.exp(-s.lg(u,s.b)+s.lg(u,s.w)-s.a0-s.c0)*h.th(-h.t+u-d(s.b))*h.th(h.t+u+d(s.w))).sum()*s.dw
            # factor E(al)=c0*Eh*Eh(.+1): constant c0^{sum(w-b)} for the single integral
        return D,G
if __name__=='__main__':
    from hp_hex import HP,approx,ctx,arb; ctx.prec=500
    h=Hx(.45,.4); c0=(h.E(0.,.3)/(h.Eh(0.,.3)*h.Eh(1.,.3))); print("check E/(Eh Eh(+1)) constant:",c0,h.E(0.,.41)/(h.Eh(0.,.41)*h.Eh(1.,.41)))
    for x,y in ((1/8,1/8),(1/4,1/2),(1/2,1/2)):
        v=V(.45,.4,8,x,y,800); q=[sum(v.P(l)).real for l in (0.,-.8)]; H=HP(.45,.4); p=[float(approx(H,8,[v.b],[v.w],[(0,0,0)],l,140)[0,0].real.mid()) for l in (0,-.8)]; print("calibration N=8",x,y,"ratio here %.8f high precision %.8f"%(q[1]/q[0],p[1]/p[0]),"s_b,s_w %.3f %.3f"%(v.sb,v.sw))
    l=.8; Ns=(8,16,32,64); md=lambda g:(g+l/2)%l-l/2
    for tau,t in ((.45,.4),(.3,.2)):
        for x,y in ((1/8,1/8),(1/8,1/4),(1/4,1/4),(1/4,3/8),(3/8,3/8),(1/2,1/2),(1/4,1/2),(1/2,1/4)):
            o=[]
            for N in Ns:
                v=V(tau,t,N,x,y,420); g=np.log(abs(sum(v.P(-l)).real/sum(v.P(0.)).real)); z=v.z; T=lambda q,l:v.h.Th(q,l); e=z+(v.sw-v.sb)/2; o.append((v.sb,v.sw,md(g),md(g-np.log(T(e,-l)*T(z,0.)/T(e,0.)/T(z,-l)))))
            print("tau",tau,"t",t,"distances",x,y,"s_b %.3f s_w %.3f"%o[-1][:2],"rule:","no shift" if o[-1][1]<o[-1][0] else "shift","| misfit no shift",' '.join("%+.1e"%q[2] for q in o),"| leading-order shift",' '.join("%+.1e"%q[3] for q in o),flush=True)
