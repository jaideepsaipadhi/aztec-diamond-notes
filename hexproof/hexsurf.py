"""PRE-REGISTERED. Perfect t-embedding of the regular hexagon, one-angle class (tau,t), side N. Corner blacks b_i (n_i=-N+1), corner whites w_j (n_j=N-1), i,j=1,2,3.
Delta_ij(f) = change of E h(f) when b_i,w_j are removed. Prediction = Aztec formula on the DOUBLE COVER with marked points p=(7/6,1/2,11/6) (blacks), q=(1/6,3/2,5/6) (whites), u=coordinate/2, theta modulus tau/2, zh=-t+N/2:
 Delta_ij = -[arg Eh(p_i,c)-arg Eh(q_j,c)]/pi + (L(zh+(q_j-p_i)/2)-L(zh)) Im(c)/(2 pi)  mod 1, c = critical point (upper half) of F_f on the cover; on the inner oval (gas) this is -(m(zh+(q_j-p_i)/2)-m(zh)).
Free: ONE global sign of h (fixed from N=4, centre). Claims: (1) invariants of M=K^-1(b_i,w_j): M11M22/(M12M21) and M12M23M31/(M21M32M13) equal those of S_ij=Th(zh+(q_j-p_i)/2)/Eh(p_i,q_j) up to e^{-kappa N}: error at N=16 < 1e-3 (tau=.3).
(2) centre face: error falls exponentially, < 1e-3 at N=16 (tau=.3). (3) liquid faces: rms error*sqrt N < 1.5 for N=8..24 and block means fall. (4) rotation symmetry: Delta_{i+1,j+1}(centre)=Delta_ij(centre) (exact)."""
import sys,subprocess,numpy as np
from concurrent.futures import ProcessPoolExecutor
from hexinv import Hx,AL,s_,region
p_=(7/6,1/2,11/6); q_=(1/6,3/2,5/6); md=lambda x:x-np.round(x)
def L(tau,v): k=np.arange(1,16); g=np.exp(-np.pi*tau/2*k*k); return -4*np.pi*(k*g*np.sin(2*np.pi*k*v)).sum()/(1+2*(g*np.cos(2*np.pi*k*v)).sum())
def runband(E,nn,w,b,prec):
    s="%d %d\n"%(nn,len(E))+"\n".join("%d %d %.17g"%e[:3] for e in E)+"\n%d %d %d %d\n"%(*w,*b); o=subprocess.run(['/tmp/band',str(prec)],input=s,capture_output=True,text=True).stdout.strip().split("\n"); return np.array([list(map(float,l.split())) for l in o[:-1]]),float(o[-1])
def build(tau,t,N):
    h=Hx(tau,t); B,W=region(N); B.sort();W.sort(); ib={b:k for k,b in enumerate(B)}; iw={w:k for k,w in enumerate(W)}; d=lambda n:float(np.dot(n,AL)); E=[]
    for w,r in iw.items():
        for i,j in ((0,1),(1,2),(2,0)):
            b=list(w); b[i]+=1; b[j]+=1; b=tuple(b)
            if b in ib: f=list(w); f[i]+=1; g=list(w); g[j]+=1; E.append((r,ib[b],h.E(AL[i],AL[j])/(h.th(h.t+d(f))*h.th(h.t+d(g))),w,b))
    m=N//2; rot=lambda v,k:tuple(v[(i-k)%3] for i in range(3)); cb=[ib[rot((-N+1,m,N-m),k)] for k in range(3)]; cw=[iw[rot((N-1,-m,-N+m),k)] for k in range(3)]; pr=250+8*N; D={}; cr={}
    for a in ((0,1),(2,2)):
        for c in ((0,1),(2,2)):
            P,x=runband(E,len(W),[cw[j] for j in a],[cb[i] for i in c],pr); cr[a,c]=x
            for x_,i in enumerate(c):
                for y_,j in enumerate(a): D[i,j]={(e[3],e[4]):P[k,2*x_+y_] for k,e in enumerate(E)}
    c12=cr[(0,1),(0,1)]; c1=runband(E,len(W),[cw[1],cw[2]],[cb[0],cb[1]],pr)[1]; c2=runband(E,len(W),[cw[1],cw[0]],[cb[1],cb[2]],pr)[1]
    return h,D,(c12,c1*c2)
def delta(D,N,f,i,j):       # sum over the path f, f+(1,-1,0), ... to the outside
    s=0.; f=list(f)
    while True:
        w=(f[0],f[1]-1,f[2]); b=(f[0]+1,f[1],f[2])
        if (w,b) not in D[i,j]: return s
        s-=D[i,j][w,b]; f[0]+=1; f[1]-=1
def crit(h,N,f,u0=None):
    e=[(AL[k],f[k]/N+s_[k]) for k in range(3)]+[(AL[k]+1,f[k]/N-s_[k]) for k in range(3)]; hh=1e-5; g=lambda u:sum(c*(np.log(h.Eh(a,u+hh)/h.Eh(a,u))-np.log(h.Eh(a,u-hh)/h.Eh(a,u))) for a,c in e)/(2*hh); T=h.tau
    v=np.real(g(np.arange(600)/300+1j*T/2)); nz=(np.sign(v)!=np.sign(np.roll(v,1))).sum()
    if nz>=6: return 'gas',.1+1j*T/2
    rng=np.random.default_rng(2)
    for k in range(60):
        u=u0 if k==0 and u0 is not None else 2*rng.random()+1j*rng.random()*T/2
        for _ in range(50):
            s=g(u)*2e-4/(g(u+1e-4)-g(u-1e-4)); u-=s*min(1,.1/abs(s))
            if abs(s)<1e-10: break
        if abs(g(u))<1e-5 and .01*T<u.imag<.49*T: return 'liquid',u
    return 'other',None
def pred(h,N,c,i,j): zh=-h.t+N/2; return -(np.angle(h.Eh(p_[i],c))-np.angle(h.Eh(q_[j],c)))/np.pi+(L(h.tau,zh+(q_[j]-p_[i])/2)-L(h.tau,zh))*np.imag(c)/(2*np.pi)
def job(a):
    tau,t,N=a; h,D,inv=build(tau,t,N); zh=-t+N/2; S=np.array([[h.Th(zh+(q_[j]-p_[i])/2)/h.Eh(p_[i],q_[j]) for j in range(3)] for i in range(3)]); si=(S[0,0]*S[1,1]/(S[0,1]*S[1,0]),S[0,1]*S[1,2]*S[2,0]/(S[1,0]*S[2,1]*S[0,2]))
    ce=[(delta(D,N,(0,0,0),i,j),pred(h,N,.1+1j*tau/2,i,j)) for i in range(3) for j in range(3)]; liq=[]
    for r in (.45,.6,.75):
        for ang in range(0,360,40):
            x=r*np.array([np.cos(np.radians(ang+120*k)) for k in range(3)]); f=[int(round(N*x[0])),int(round(N*x[1]))]; f.append(-sum(f)); 
            if max(map(abs,f))>N-2: continue
            k,c=crit(h,N,f)
            if k!='liquid': continue
            blk=[]
            for g in ((0,0,0),(1,-1,0),(0,1,-1),(-1,0,1),(-1,1,0),(0,-1,1),(1,0,-1)):
                f2=tuple(np.add(f,g)); 
                if max(map(abs,f2))>N-2: continue
                k2,c2=crit(h,N,f2,c)
                if k2=='liquid': blk.append([(delta(D,N,f2,i,j),pred(h,N,c2,i,j)) for i in range(3) for j in range(3)])
            liq.append(np.array(blk))
    return a,inv,si,ce,liq
if __name__=='__main__':
    J=[(.3,.1,N) for N in (4,7,8,12,13,16,20)]+[(.6,.2,N) for N in (4,8,12,13,16,20,24)]
    sg=None
    with ProcessPoolExecutor(2) as ex:
        for a,inv,si,ce,liq in ex.map(job,J):
            if sg is None: sg=min((1,-1),key=lambda s:max(abs(md(s*x-y)) for x,y in ce)); print("global sign",sg)
            e=[abs(md(sg*x-y)) for x,y in ce]; E=[md(sg*b[...,0]-b[...,1]) for b in liq]; r=np.sqrt(np.mean([np.mean(x**2) for x in E])) if E else np.nan; bm=np.sqrt(np.mean([np.mean(x.mean(0)**2) for x in E])) if E else np.nan
            print("tau,t,N",a,"| invariants exact %.7f %.7f formula %.7f %.7f"%(*inv,*si),"| centre max error %.1e"%max(e),"| liquid faces",len(E),"rms %.3f rms*sqrtN %.2f block means %.3f"%(r,r*a[2]**.5,bm),flush=True)
            if a[2]==16: print("    centre Delta exact",np.round([sg*x for x,_ in ce],4).tolist(),"formula",np.round([y for _,y in ce],4).tolist(),flush=True)
