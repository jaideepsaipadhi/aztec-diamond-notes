"""Crossing segment near a cusp of the gas region of O_j where two maxima and the minimum between them merge (F_x' = F_x''=F_x'''=0, F_x''''<0).
Segment ell = {x_c+eps*u+beta*delta} inside G, delta.l''(th_c)=0, u into G.  Claims for ALL x,y on ell:  c-(x)-c+(y) <= (1-kappa) d(x,y),  d(x,y)=max_O (F_x-F_y).
Also: number of cusps of this type (>=2 per gas region by the swap-curve argument: the curve {two maxima equal} ends only at them), and ell crosses the swap curve once."""
# levels are stored relative to lambda(x)=x.l(c0); mean over O of delta.h = -delta.l(c0) converts back
import numpy as np,sys,collections
src=open('signs_oval.py').read(); i=src.index("    sc=lambda"); ns={}; exec(src[:i]+"    return F,F1,F2,F3 if 0 else None,h1,h2,a1,a2,b1,b2,x1,x2,der\n",ns); BM=ns['BM']; run=ns['run']
def go(s,c0,eps,n=1024):
    F,F1,F2,_,h1,h2,a1,a2,b1,b2,x1,x2,der=run(s,c0,n); T=F1*0+der(F,3)+x1*der(h1,3)+x2*der(h2,3); Q=der(F,4)+x1*der(h1,4)+x2*der(h2,4); z=np.where(T*np.roll(T,-1)<0)[0]; res=[]; H1,H2=[np.fft.ifft(np.concatenate([np.fft.fft(h)[:n//2],np.zeros(3*n),np.fft.fft(h)[n//2:]])).real*4 for h in (h1,h2)]; F4=np.fft.ifft(np.concatenate([np.fft.fft(F)[:n//2],np.zeros(3*n),np.fft.fft(F)[n//2:]])).real*4; size=np.hypot(np.ptp(x1),np.ptp(x2)); nt=[0,0]
    for sg in (1,-1):
        for k in z:
            if sg*Q[k]>=0: continue
            nt[0 if sg>0 else 1]+=1; xc=sg*np.array([x1[k],x2[k]]); de=np.array([-b2[k],a2[k]]); de/=np.linalg.norm(de)
            # direction into G: raise the second derivative: u.l''>0, u.l'=0
            u=np.array([-b1[k],a1[k]]); u/=np.linalg.norm(u); u*=np.sign(u@np.array([a2[k],b2[k]])); x0=xc+eps*size*u
            def lv(x):
                f=sg*F4+x[0]*H1+x[1]*H2; M=np.where((f>np.roll(f,1))&(f>=np.roll(f,-1)))[0]; m=np.where((f<np.roll(f,1))&(f<=np.roll(f,-1)))[0]
                return None if len(M)!=2 else (f[M].min(),f[m].max(),f[M[0]]>f[M[1]])
            def edge(sn):
                lo,hi=0.,size*.5
                if lv(x0) is None: return None
                for _ in range(40):
                    c=(lo+hi)/2; lo,hi=(c,hi) if lv(x0+sn*c*de) is not None else (lo,c)
                return lo
            e1,e2=edge(-1),edge(1)
            if e1 is None or e2 is None: res.append(None); continue
            be=np.linspace(-e1,e2,42)[1:-1]; P=[x0+t*de for t in be]; V=[lv(p) for p in P]
            if any(v is None for v in V): res.append(None); continue
            cp=np.array([v[0] for v in V]); cm=np.array([v[1] for v in V]); sw=sum(V[q][2]!=V[q+1][2] for q in range(len(V)-1)); hd=de[0]*H1+de[1]*H2; mu_=hd.mean(); hd=hd-mu_; B=be[:,None]-be[None]; d=np.where(B>0,B*hd.max(),B*hd.min()); off=B!=0; res.append((float(((cm[:,None]-cp[None]-B*mu_)/np.where(off,d,1))[off].max()),sw,float((cp-cm).min()>0)))
    return nt,res
if __name__=='__main__':
    for tau in map(float,sys.argv[1:]):
        s=BM(tau); N=collections.Counter(); W={}; bad=collections.Counter()
        for y in np.linspace(.1,.85,8):
            for xx in np.arange(5)/15+.021:
                for eps in (.01,.03):
                    nt,r=go(s,xx+.5j*y*tau,eps)
                    if eps==.01: N.update(nt)
                    for q in r:
                        if q is None: bad[eps]+=1
                        else: W.setdefault(eps,[]).append(q)
        print("RES tau",tau,"cusps of this type per gas region",dict(N),"|"," | ".join("eps %.2f: segments %d (unusable %d), max (c-(x)-c+(y))/d(x,y) = %.3f, swaps per segment %s"%(e,len(w),bad[e],max(q[0] for q in w),dict(collections.Counter(q[1] for q in w))) for e,w in W.items()),flush=True)
