"""Conditions the proof of Theorem X really uses, for a given centred shape (A=B=a, levels per unit N).
(a) on each ray s(-1,-1,2) from the centre to the boundary: zeta_r(s)=min F on V_{q_i},V_{q_j} > e_r(s)=max F on V_{p_i},V_{p_j}.
(b) there is a weight phi with e_r<phi_r<zeta_r and phi_r(s)-phi_r'(s')<(2s+s')Zmin for different rays (minimal solution computed; margin = min zeta-phi).
(c) on the cut x(1,-1,0): best circles Z>=H.
Prints the margins and the largest rho for which (a),(b) hold, compared with rho_c."""
from threshold import *
from levels_liq import around
V=np.linspace(.0005,.5,500); PP=sorted(v+2*z for v in p for z in (-1,0,1)); QQ=sorted(v+2*z for v in q for z in (-1,0,1))
class Lines:
    def __init__(s,h):
        s.h=h; y=1j*h.tau*V; lg=lambda x,u:np.log(abs(h.Eh(x,u))); s.D={(m,k):lg(p[k],q[m]+y)-lg(q[k],q[m]+y) for m in range(3) for k in range(3)}; s.D2={(m,k):lg(p[k],p[m]+y)-lg(q[k],p[m]+y) for m in range(3) for k in range(3)}
        le=lambda x,u:np.log(abs(h.E(x,u))); s.l={(m,k):le(AL[k],AL[m]+y) for m in range(3) for k in range(3)}; s.Z=(le(0,.5+y)-le(0,1/6+y)).min()
    def ab(s,sh,ns=60):
        a=[(sh[1]+sh[2])/2,(sh[0]+sh[2])/2,(sh[0]+sh[1])/2]; E=[];G=[]
        for k in range(3):
            o=[m for m in range(3) if m!=k]; S=np.linspace(0,a[k]/2,ns); e=[];g=[]
            for t in S:
                x=[-t]*3; x[k]=2*t; f=lambda D,m:sum(a[c]*D[m,c]+x[c]*s.l[m,c] for c in range(3)); e.append(max(f(s.D2,m).max() for m in o)); g.append(min(f(s.D,m).min() for m in o))
            E.append((S,np.array(e))); G.append(np.array(g)-np.array(e))
        ph=[e.copy() for _,e in E]     # minimal weight: phi>=e, phi_r'(s')>=phi_r(s)-(2s+s')Zmin for r!=r'; feasible iff phi<zeta
        for _ in range(6):
            c=[max((ph[r]-2*E[r][0]*s.Z).max() for r in range(3) if r!=r2) for r2 in range(3)]; ph=[np.maximum(ph[r],c[r]-E[r][0]*s.Z) for r in range(3)]
        return min(g.min() for g in G),min((G[r]+E[r][1]-ph[r]).min() for r in range(3))
def cut(h,sh,nx=240,ny=30):
    from types import SimpleNamespace as NS
    a=[(sh[1]+sh[2])/2,(sh[0]+sh[2])/2,(sh[0]+sh[1])/2]; re=(np.arange(2*nx)+.5)*2/nx-1.; U=re[None,:]+1j*np.maximum(np.linspace(0,1,ny+1)*h.tau/2,1e-7)[:,None]; R=F0(h,sh,U); LE=[np.log(abs(h.E(AL[k],U))) for k in range(3)]; g=NS(re=re); m=9
    for t in np.linspace(.02,.97,16)*min(a[0],a[1]):
        F=R+t*LE[0]-t*LE[1]; m=min(m,around(g,F,p[1],PP)+around(g,-F,q[0],QQ))
    return m
if __name__=='__main__':
    import sys
    for tau in (.15,.3,.45,.7,1.):
        h=Hx(tau,0.); Q=Lines(h)
        for nm,d in (("1+rho",(0,0,1)),("1-rho",(0,0,-1))):
            r0=rc(h,d); ok=lambda r:min(Q.ab([1+r*x for x in d]))>0; lo,hi=0,r0*1.02
            for _ in range(14): m=(lo+hi)/2; lo,hi=(m,hi) if ok(m) else (lo,m)
            sh=[1+.98*lo*x for x in d]; print("RES tau",tau,"sides (1,1,%s): threshold rho_c %.4f | proof conditions (a),(b) hold up to %.4f | at .98 of that: (a) %.4f (b) %.4f, (c) min Z-H %.4f"%(nm,r0,lo,*Q.ab(sh),cut(h,sh)),flush=True)
