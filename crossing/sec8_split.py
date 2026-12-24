# Claim: twisted parametrix  P_l(x,w) = e^{k l} G(x,w) + D_l(x,w) for ALL pairs (normalization corrected in the right/lower quadrant), where
#  G = full plane gas kernel (one vertical loop in the long arc free of poles of g_{x,w}),
#  D = double integral over zeta in V_{-1/4},V_{1/4} (or V_{1/4},V_{3/4}) and eta in V_0,V_{1/2} (or V_{-1/2},V_0).
import numpy as np
src=open('sec8.py').read(); base=src[:src.index("if __name__")].replace("np.exp(l*si)","np.exp(-l*si)"); g={}; exec(base,g); build=g['build']; f=g['f']; T=f.T; cth=g['cth']
def run(n,l,N=240):
    K0,Kl,P,W,B=build(n,l); bx=list(B); wy=list(W); ang=(0.,.25,.5,.75); j0=n+.5
    z=-f.t+n*(f.g-f.b); z0=z-round(z); s=(np.arange(N)+.5)/N; du=T*s*0+T/N/(2*np.pi)   # du/(2 pi i), u=c+iTs
    cs=[-.5,-.375,-.25,-.125,0.,.125,.25,.375,.5,.75]; pt={c:c+1j*T*s+0j for c in cs}
    lE={(c,q):f.E(x,p) for c,p in pt.items() for q,x in enumerate(ang)}
    FZ=lambda c:np.array([f.th(-f.t+pt[c]-f.d(*b))*np.prod([lE[c,q]**(-float(e)) for q,e in enumerate(f.ex(*b,n)) if e],axis=0)*du for b in bx])
    FW=lambda c:np.array([f.th(f.t+pt[c]+f.d(*w))*np.prod([lE[c,q]**float(e) for q,e in enumerate(f.ex(*w,n)) if e],axis=0)*du for w in wy])
    Z={c:FZ(c) for c in (-.25,.25,.75)}; H={c:FW(c) for c in (-.5,0.,.5)}
    S=lambda c,e:cth(z0+pt[e][None,:]-pt[c][:,None],l)/cth(z0,l)/f.E(pt[c][:,None],pt[e][None,:])
    dbl=lambda c,e:Z[c]@S(c,e)@H[e].T
    L={(c,e):dbl(c,e) for c in Z for e in H}
    def G(b,w):
        ex=[q-p for p,q in zip(f.ex(*b,n),f.ex(*w,n))]; pos=[ang[q] for q in range(4) if ex[q]<0]   # poles
        best=None
        for c in (-.125,.125,.375,-.375):          # the loop opposite to the poles
            m=min([abs((c-a+.5)%1-.5) for a in pos] or [1]); 
            if best is None or m>best[0]: best=(m,c)
        c=best[1]; return (f.th(f.t+pt[c]+f.d(*w))*f.th(-f.t+pt[c]-f.d(*b))*np.prod([lE[c,q]**float(x) for q,x in enumerate(ex) if x],axis=0)*du).sum()
    Gm=np.array([[G(b,w) for w in wy] for b in bx]); el=np.exp(l)
    # definition used in the paper: R = {b right of the axis}, w lower/upper; V-=V_{-1/4}, V+=V_{1/4}, V_{3/4}=e^l V-
    I=lambda c,e:sum(sj*L[c,h] for h,sj in zip(((0.,.5) if e=='up' else (-.5,0.)),(1,-1)))
    Vm={e:I(-.25,e) for e in ('up','lo')}; Vp={e:I(.25,e) for e in ('up','lo')}; V3={e:I(.75,e) for e in ('up','lo')}
    print("n",n,"l",l,"| V_{3/4} = e^l V_{-1/4}: %.0e"%max(abs(V3[e]-el*Vm[e]).max()/abs(V3[e]).max() for e in V3),end=" ")
    PP=np.zeros((len(bx),len(wy)),complex); br=np.array([b[0]>n for b in bx]); wl=np.array([w[1]<j0 for w in wy]); wr=np.array([w[0]>n for w in wy])
    for j,w in enumerate(wy):
        if wl[j]: left=Gm[:,j]+Vm['lo'][:,j]-Vp['lo'][:,j]; right=el*Gm[:,j]+el*Vm['lo'][:,j]-Vp['lo'][:,j]
        else:     left=Gm[:,j]-Vm['up'][:,j]+Vp['up'][:,j]; right=Gm[:,j]-el*Vm['up'][:,j]+Vp['up'][:,j]
        PP[:,j]=np.where(br,right,left)*(1/el if wl[j] and wr[j] else 1)
    if l==0: print("| K P = 1: %.0e"%abs(K0@PP-np.eye(len(wy))).max(),end=" ")
    E=Kl@PP-np.eye(len(wy)); ax=np.array([w[0]==n for w in wy]); print("| rows off the axis %.0e"%abs(E[~ax]).max(),end=" ")
    # predicted error on the axis, K_R = part of K with the right neighbours
    KR=K0*br[None,:]; Ep=np.zeros_like(E); wj=np.array([w[1] for w in wy]); exc=ax&(abs(wj-j0)<1.6)
    for j in range(len(wy)):
        c=1/el if wl[j] and wr[j] else 1
        for i in np.where(ax)[0]:
            lo=wl[i]
            if lo and wl[j]: v=(1-1/el)*KR[i]@Vp['lo'][:,j]
            elif not lo and not wl[j]: v=(1-el)*KR[i]@Vm['up'][:,j]
            elif not lo and wl[j]: v=(el-1)*KR[i]@(Gm[:,j]+Vm['lo'][:,j])
            else: v=(1/el-1)*KR[i]@(Gm[:,j]+Vp['up'][:,j])
            Ep[i,j]=c*v
    q=ax&~exc; print("| axis rows, except next to f: |E - predicted| = %.0e of %.1e"%(abs(E[q]-Ep[q]).max(),abs(E[q]).max()))
    d=np.array([[max(abs(w[0]-b[0]),abs(w[1]-b[1])) for w in wy] for b in bx]); print("    gas kernel G: max by distance 1,3,5,..:",' '.join('%.1e'%abs(Gm)[d==k].max() for k in range(1,2*n,2)),flush=True)
for n,l in ((4,0.),(4,.7),(6,-.5),(8,.8),(8,2.)): run(n,l)
