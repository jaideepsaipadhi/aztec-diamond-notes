"""PRE-REGISTERED. Aztec diamond with Fock weights, genus 1 and 2. Notation of Theorem Q; q = critical point in R_0 (upper half) of
 F = X log E(alpha,.) - (1-Y) log E(beta,.) + (1-X) log E(gamma,.) - Y log E(delta,.), (X,Y) = face/(2n).
(1) liquid region: Delta_xy(f) = -(arg E(x,q)-arg E(y,q))/pi + (L(z_n-u(x)+u(y))-L(z_n)).Im u(q)/pi mod Z, L = grad log th. Error O(n^{-1/2}). Signs fixed by the gas formula (checked first: constant on each inner oval and equal to it).
(2) exact at every n: a_n^2 = - S(a,D)S(g,U)/(S(a,U)S(g,D)), S(x,y)=th(z_n-u(x)+u(y))/E(x,y), for the cross ratio of K^{-1} at the corners.
Success: (2) to 1e-6 (genus 1) / 1e-3 (genus 2, truncated products). (1): at 6 liquid points per curve the max error over the four pairs times sqrt(n) stays < 1.5 for n=12..36 and the median error at n=36 is below that at n=12. No free parameter."""
import sys,numpy as np
sys.path.insert(0,'../crossing')
from concurrent.futures import ProcessPoolExecutor
from flint import arb,arb_mat,ctx
from fock import F as F1,K
from genus2 import F2,Kf,PAR
md=lambda x:x-np.round(x)
class G1:
    def __init__(s,T=.35,ang=(0,.2,.45,.8),t=.13): s.w=F1(T,ang,t); s.ang=ang; s.t=np.array([t]); s.uu=[np.array([x]) for x in ang]; s.Y=np.array([[T]]); s.k=np.arange(-12,13)[:,None]; s.wt=np.exp(-np.pi*T*s.k[:,0]**2)
    def E(s,x,u): return s.w.E(x,u)
    def imu(s,q): return np.array([q.imag])
    def oval(s,i,n=60): return np.arange(n)/n+1j*s.Y[0,0]/2
    def model(s): return s.w
class G2:
    def __init__(s): s.f=F2(**PAR); s.ang=s.f.ang; s.t=s.f.t; s.uu=s.f.Aab; s.Y=s.f.Y; s.k=s.f.k; s.wt=s.f.w
    def E(s,x,u):      # vectorised version of genus2.F2.E
        if np.ndim(u): return s.f.E(x,u)
        a,b,c,d=s.f.half[:,0,0],s.f.half[:,0,1],s.f.half[:,1,0],s.f.half[:,1,1]; gx=(a*x+b)/(c*x+d); gu=(a*u+b)/(c*u+d); return (u-x)*np.prod((x-gu)*(u-gx)/((x-gx)*(u-gu)))
    def imu(s,q): return np.array([-np.sum(np.log(np.abs((q-c[:,1])/(q-c[:,0]))))/(2*np.pi) for c in s.f.cos])
    def oval(s,i,n=60): return s.f.c[i]+s.f.r[i]*np.exp(2j*np.pi*(np.arange(n)+.3)/n)
    def model(s): return Kf(s.f)
def L(g,z): a=2*np.pi*g.k@z; return -2*np.pi*(g.wt*np.sin(a))@g.k/(g.wt*np.cos(a)).sum()
def th(g,z): return (g.wt*np.cos(2*np.pi*g.k@z)).sum()
def zn(g,n): return -g.t+n*(g.uu[2]-g.uu[1])
def pred(g,z,q,x,y): return -(np.angle(g.E(g.ang[x],q))-np.angle(g.E(g.ang[y],q)))/np.pi+(L(g,z-g.uu[x]+g.uu[y])-L(g,z))@g.imu(q)/np.pi
def mean(g,z): Yi=np.linalg.inv(g.Y); v=g.k+z; w=np.exp(-np.pi*np.einsum('ai,ij,aj->a',v,Yi,v)); return (g.k*w[:,None]).sum(0)/w.sum()
def crit(g,X,Y,u0=None):
    c=(X,-(1-Y),1-X,-Y); h=1e-5; f=lambda u:sum(ci*(np.log(g.E(x,u+h)/g.E(x,u))-np.log(g.E(x,u-h)/g.E(x,u))) for ci,x in zip(c,g.ang))/(2*h)
    rng=np.random.default_rng(1)
    for att in range(300 if u0 is None else 3):
        if att==0 and u0 is not None: u=u0
        elif isinstance(g,G1): u=rng.random()+1j*rng.random()*g.Y[0,0]/2
        else: u=rng.uniform(-4,4)+1j*rng.uniform(.02,4)
        for _ in range(60):
            d=(f(u+1e-4)-f(u-1e-4))/2e-4; s=f(u)/d; u=u-s*min(1,.2/abs(s))
            if abs(s)<1e-10: break
        if abs(f(u))<1e-6:
            if isinstance(g,G1): ok=.01*g.Y[0,0]<u.imag<.49*g.Y[0,0]
            else: ok=u.imag>.02 and all(abs(u-c0)>r0*1.02 for c0,r0 in zip(g.f.c,g.f.r)) and abs(u)<60
            if ok: return u
    return None
PT=[(.5,.12),(.12,.5),(.88,.5),(.5,.88),(.25,.25),(.75,.75),(.75,.25),(.25,.75),(.4,.15),(.6,.85),(.15,.6),(.85,.4)]
def solve(a):
    gi,n,faces=a; ctx.prec=400; g=(G1,G2)[gi](); M,W,B=K(g.model(),n); C=M.tocoo(); N=M.shape[0]; mid=2*(n//4)+1; iw=2*(n//4); cb=[B[1,mid],B[2*n-1,mid]]; cw=[W[iw,2],W[iw,2*n]]; Mm=arb_mat(N,N); Mt=arb_mat(N,N); R=arb_mat(N,2); S=arb_mat(N,2)
    for k,b,v in zip(C.row,C.col,C.data): Mm[int(k),int(b)]=arb(float(v)); Mt[int(b),int(k)]=arb(float(v))
    for q in (0,1): R[cw[q],q]=1; S[cb[q],q]=1
    col=Mm.solve(R,algorithm='approx'); row=Mt.solve(S,algorithm='approx'); Wi={k:v for v,k in W.items()}; Bi={k:v for v,k in B.items()}; out=[]
    for i0,j0 in faces:
        d=[]
        for x in (0,1):
            for y in (0,1):
                s=arb(0)
                for k,b,v in zip(C.row,C.col,C.data):
                    k,b=int(k),int(b)
                    if min(Wi[k][0],Bi[b][0])==i0 and (Wi[k][1]+Bi[b][1])/2<j0: s=s-(1 if Bi[b][0]>Wi[k][0] else -1)*row[k,x]*arb(float(v))*col[b,y]
                d.append(float((s/col[cb[x],y]).mid()))
        out.append(d)
    return out,float((col[cb[0],0]*col[cb[1],1]/(col[cb[0],1]*col[cb[1],0])).mid())
XY=[(0,3),(0,1),(2,3),(2,1)]        # (L,D),(L,U),(R,D),(R,U): angle indices
if __name__=='__main__':
    for gi,G in ((0,G1),(1,G2)):
        g=G(); z=zn(g,12)
        for i in range(len(g.Y)): print("genus",gi+1,"oval",i,"formula on the oval: spread %.0e, against gas formula %.0e"%(max(np.ptp(md(np.array([pred(g,z,q,x,y) for q in g.oval(i)])-pred(g,z,g.oval(i)[0],x,y))) for x,y in XY),max(abs(md(pred(g,z,g.oval(i)[0],x,y)+(mean(g,z-g.uu[x]+g.uu[y])-mean(g,z))[i])) for x,y in XY)))
        pts=[p for p in PT if crit(g,*p) is not None][:6]; Ns=(12,16,20,28,36); fc={n:[(int(round(2*n*X))//2*2,int(round(2*n*Y))//2*2+1) for X,Y in pts] for n in Ns}; print("liquid points",pts)
        with ProcessPoolExecutor(2) as ex: res=dict(zip(Ns,ex.map(solve,[(gi,n,fc[n]) for n in Ns])))
        for n in Ns:
            z=zn(g,n); er=[]
            for (i0,j0),d in zip(fc[n],res[n][0]):
                q=crit(g,(i0+.5)/(2*n),j0/(2*n)); er.append(max(abs(md(v-pred(g,z,q,x,y))) for v,(x,y) in zip(d,XY)) if q is not None else np.nan)
            S=lambda x,y:th(g,z-g.uu[x]+g.uu[y])/np.real(g.E(g.ang[x],g.ang[y]+0j)); cr=S(0,3)*S(2,1)/(S(0,1)*S(2,3)); print("genus",gi+1,"n",n,"errors",' '.join("%.3f"%e for e in er),"| max*sqrt(n) %.2f median %.4f"%(np.nanmax(er)*n**.5,np.nanmedian(er)),"| -a_n^2 exact %.8f formula %.8f"%(res[n][1],cr),flush=True)
