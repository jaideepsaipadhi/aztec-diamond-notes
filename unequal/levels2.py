"""Level structure of F_x on the upper half S_+ of the genus 2 cover (two sheets of the strip 0<Im u<tau/2, glued across the segment from the outer oval up to c0).
F_x = +-G(u) + x.l(u), G = Re int omega, G(c0)=0.
(A) z: multipliers of kappa along O_j and V_j (algebra of step 1).
(B) liquid points x, i=argmin, k=argmax: Z_i = lowest level at which the sublevel component of p_i reaches a hole, c0 or another p; H_k dual. Claim Z_i >= c(x) >= H_k.
(C) rays x=s(-a..): flood from {p_i,p_j} (the two tied minima) until it reaches a hole, c0 or p_k: zeta*(s); gap(s)=zeta*-c(x)."""
import sys,heapq,numpy as np
from genus2 import G2,AL
class Lev:
    def __init__(s,tau,a,nx=200,ny=32):
        s.tau=tau; s.a=np.array(a,float); s.g=g=G2(tau); s.P=g.solve(a)[0][1]; c0=s.P[0]; s.c0=c0=(c0.real%1)+1j*c0.imag; s.P=(c0,s.P[1],s.P[2]); s.C=s.a[2]/g.res(s.P)[2]
        s.nx,s.ny=nx,ny; s.re=c0.real+(np.arange(nx)+.5)/nx; s.im=tau/2*np.linspace(0,1,ny+1); s.im[0]=1e-4
        # G by integrating down from the inner oval on each vertical line; constant from G(c0)=0
        n=4001; x=c0.real+np.linspace(0,1,n); up=x+1j*tau/2; sqo=g.sq(up,c0); y=g.h(up,s.P); s.reality=abs(y.imag).max()/abs(y).max(); Go=np.concatenate([[0],np.cumsum((y.real[1:]+y.real[:-1])/2)])*(x[1]-x[0])
        s.G=np.zeros((ny+1,nx)); m=60
        for j,r in enumerate(s.re):
            v=np.linspace(tau/2,s.im[0],ny*m+1); z=g.h(r+1j*v,s.P); k=np.argmin(abs(x-r)); z=z*np.sign(np.real(sqo[k]/g.sq(r+1j*v,c0)[0])); I=np.concatenate([[0],np.cumsum((z[1:]+z[:-1])/2*(v[1]-v[0])*1j)]).real; vals=np.interp(r,x,Go)+I; s.G[:,j]=np.interp(-s.im,-v,vals)
        # constant: value at c0 along the vertical line just next to c0, extrapolated as (distance)^(3/2) from both sides
        w=np.interp(c0.imag,s.im,s.G[:,0]),np.interp(c0.imag,s.im,s.G[:,-1]); s.off=.5*(w[0]+w[1]); s.G=(s.G-s.off)*s.C; s.asym=abs(w[0]-w[1])
        U=s.re[None,:]+1j*s.im[:,None]; s.l=np.array([np.log(abs(g.t1(U-b))) for b in AL]); s.jc=np.searchsorted(s.im,c0.imag)
        # marked points on the outer oval: sign of G near the axis on sheet 0
        s.mark={}
        for k,b in enumerate(AL):
            j=int(np.argmin(abs((s.re-b+.5)%1-.5)))
            for sh in (0,1): s.mark['q' if (s.G[0,j]*(1,-1)[sh])>0 else 'p',k]=(sh,0,j)
    def F(s,x): L=np.tensordot(np.array(x),s.l,1); return np.stack([s.G+L,-s.G+L])
    def flood(s,F,src,targets,holes=False):   # lowest max-level path from src nodes to a target node
        best=np.full(F.shape,np.inf); H=[]
        for q in src: best[q]=-np.inf; H.append((-np.inf,q))
        heapq.heapify(H); ny,nx=F.shape[1:]
        while H:
            v,(sh,r,c)=heapq.heappop(H)
            if v>best[sh,r,c]: continue
            if (sh,r,c) in targets or (holes and r==ny-1): return v,('hole%d'%sh if r==ny-1 else targets[sh,r,c])
            for dr in (-1,0,1):
                for dc in (-1,0,1):
                    a,b=r+dr,c+dc; h=sh
                    if not 0<=a<ny: continue
                    if b<0 or b>=nx:
                        b%=nx
                        if max(a,r)<s.jc: h=1-sh       # crossing below c0: other sheet
                    w=max(v,F[h,a,b])
                    if w<best[h,a,b]: best[h,a,b]=w; heapq.heappush(H,(w,(h,a,b)))
        return np.inf,None
    def crit(s,x):    # interior saddles: winding number -1 of the gradient round a 3x3 ring; columns padded across the cut
        F0=s.F(x); p=4; up=(np.arange(s.ny+1)>=s.jc)[:,None]; hx=s.re[1]-s.re[0]; out=[]
        for sh in (0,1):
            f=np.hstack([np.where(up,F0[sh][:,-p:],F0[1-sh][:,-p:]),F0[sh],np.where(up,F0[sh][:,:p],F0[1-sh][:,:p])]); an=np.arctan2(np.gradient(f,s.im,axis=0),np.gradient(f,hx,axis=1)); ring=[(-1,-1),(-1,0),(-1,1),(0,1),(1,1),(1,0),(1,-1),(0,-1)]
            A=np.stack([an[1+i_:s.ny+i_,1+j_:f.shape[1]-1+j_] for i_,j_ in ring]); w=(((np.roll(A,-1,0)-A+np.pi)%(2*np.pi))-np.pi).sum(0)/(2*np.pi)
            for r,c in zip(*np.where(np.round(w)==-1)):
                R,C=r+1,c+1-p
                if R<2 or R>s.ny-2 or not -1<=C<=s.nx: continue
                if abs(R-s.jc)<=2 and min(C%s.nx,(-C)%s.nx)<=4: continue      # the branch point itself
                h=sh if 0<=C<s.nx or R>=s.jc else 1-sh; out.append((F0[h][R,C%s.nx],h,R,C%s.nx))
        d=[]
        for o in out:
            if all(abs(o[0]-q[0])>.02 or abs(o[2]-q[2])>4 for q in d): d.append(o)
        return d
    def tg(s,ex,c0=True): return {**{s.mark['p',k]:'p%d'%k for k in range(3) if k not in ex},(0,s.jc,0):'c0',(1,s.jc,0):'c0',(0,s.jc,s.nx-1):'c0',(1,s.jc,s.nx-1):'c0'}
    def tgq(s,ex,c0=True): return {**{s.mark['q',k]:'q%d'%k for k in range(3) if k not in ex},(0,s.jc,0):'c0',(1,s.jc,0):'c0',(0,s.jc,s.nx-1):'c0',(1,s.jc,s.nx-1):'c0'}
if __name__=='__main__':
    rng=np.random.default_rng(0); nb=lambda T:{k:v for k,v in T.items() if v!='c0'}
    for tau,a in ((.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.))):
        S=Lev(tau,a); D={'sepZ':[],'sepH':[],'c0Z':[],'c0H':[]}; n=0; tr=0
        while n<60 and tr<400:
            x=rng.uniform(-1,1,2)*np.array(a[:2]); x=np.array([x[0],x[1],-x.sum()]); tr+=1
            if abs(x[2])>a[2]: continue
            cr=S.crit(x)
            if len(cr)!=1: continue
            n+=1; c=cr[0][0]; F=S.F(x); i,k=int(np.argmin(x)),int(np.argmax(x)); Fc0=F[0][S.jc,0]
            D['sepZ'].append((S.flood(F,[S.mark['p',i]],nb(S.tg([i])))[0]-c,*np.round(x,2))); D['sepH'].append((c+S.flood(-F,[S.mark['q',k]],nb(S.tgq([k])))[0],*np.round(x,2)))
            z,e=S.flood(F,[S.mark['p',i]],S.tg([i])); D['c0Z'].append((z-c if e=='c0' else 9.,*np.round(x,2))); z,e=S.flood(-F,[S.mark['q',k]],S.tgq([k])); D['c0H'].append((c+z if e=='c0' else 9.,*np.round(x,2)))
        print("RES tau",tau,"a",a,"liquid points",n,"|"," | ".join("%s min %.3f at %s, negative(<-.01) %d"%(k,*[(min(v)[0]),min(v)[1:],sum(q[0]<-.01 for q in v)]) for k,v in D.items()),flush=True)
        for k in range(3):
            o=[]
            for f in (.3,.45,.6,.7,.8,.9,.97):
                x=np.array([-.5,-.5,-.5]); x[k]=1.; x=x*f*a[k]; cr=S.crit(x)
                if len(cr)!=1: o.append("%.2f:-"%f); continue
                ij=[m for m in range(3) if m!=k]; F=S.F(x); z=S.flood(F,[S.mark['p',m] for m in ij],nb(S.tg(ij)))[0]; h=-S.flood(-F,[S.mark['q',k]],nb(S.tgq([k])))[0]; o.append("%.2f: %.3f/%.3f"%(f,z-cr[0][0],cr[0][0]-h))
            print("RES   ray",k,"(zeta*-c)/(c-e*):"," ".join(o),flush=True)
