import numpy as np
from scipy.integrate import quad
from genE0 import analyse
def trace(wh,wv):
    d=analyse(wh,wv); rr,Pl,c=d['rr'],d['Pl'],d['c']
    sp=sorted(set([0.0]+[b for b in d['br'] if abs(b)>1e-12]+d['zer']))
    edges=[-np.inf]+sp+[np.inf]
    def lim(z,side,k,n):
        # limit of root k at boundary z from given side: returns (kind,value)
        if np.isinf(z):
            Z=np.sign(z)*1e8; q=rr(Z); return ('inf',q[k]/Z) if len(q)==n else None
        e=1e-7*max(1,abs(z)); q=rr(z+side*e); return ('fin',q[k]) if len(q)==n else None
    arcs=[]
    for a,b in zip(edges[:-1],edges[1:]):
        m=(a+b)/2 if np.isfinite(a) and np.isfinite(b) else (b-1-abs(b) if np.isfinite(b) else a+1+abs(a))
        n=len(rr(m))
        for k in range(n):
            if a>=d['zmin']-1e-12 and b<=d['zmax']+1e-12 and k in d['pair']: continue   # bounded oval
            g=lambda z,k=k,n=n: (1/Pl(z,rr(z)[k])) if len(rr(z))==n else 0.0
            isb=lambda x: np.isfinite(x) and any(abs(x-bb)<1e-9*max(1,abs(x)) for bb in d['br'])
            def fin(lo,hi,h=g):
                al=-0.5 if isb(lo) else 0.0; be=-0.5 if isb(hi) else 0.0
                if al==0 and be==0: return quad(h,lo,hi,limit=800,epsabs=1e-13,epsrel=1e-12)[0]
                fs=lambda z: float(np.real(h(z)))*(abs(z-lo)**(-al) if al else 1)*(abs(hi-z)**(-be) if be else 1)
                return quad(fs,lo,hi,weight='alg',wvar=(al,be),limit=800,epsabs=1e-13,epsrel=1e-12)[0]
            def tail(lo_t,hi_t,zb):
                # integral over z in tail via t=1/z between t-limits; branch point at t=1/zb possibly
                h=lambda t: g(1/t)/t**2
                tb=1/zb if (zb is not None and isb(zb)) else None
                lo,hi=sorted((lo_t,hi_t))
                al=-0.5 if (tb is not None and abs(lo-tb)<1e-15+1e-9*abs(tb)) else 0.0
                be=-0.5 if (tb is not None and abs(hi-tb)<1e-15+1e-9*abs(tb)) else 0.0
                fs=lambda t: float(np.real(h(t)))*(abs(t-lo)**(-al) if al else 1)*(abs(hi-t)**(-be) if be else 1)
                v=quad(fs,lo,hi,weight='alg',wvar=(al,be),limit=800,epsabs=1e-14,epsrel=1e-12)[0] if (al or be) else quad(h,lo,hi,limit=800,epsabs=1e-14,epsrel=1e-12)[0]
                return v
            if np.isfinite(a) and np.isfinite(b):
                if a<0<b or False: I=fin(a,0)+fin(0,b)
                else: I=fin(a,b)
            elif np.isfinite(a):
                # z from a to +inf  ->  t from 1/a down to 0+ ; dz = -dt/t^2 handled by sign
                I=tail(1e-300,1/a,a) if a>0 else None
            else:
                I=tail(1/b,-1e-300,b) if b<0 else None
            I=-I if (I is not None and False) else I
            arcs.append(dict(a=a,b=b,k=k,n=n,I=c*I,La=lim(a,+1,k,n),Lb=lim(b,-1,k,n)))
    return d,arcs
def endpoints(d,arcs):
    # nodes: (location, value) ; tentacles: lam->0 at zer, z=0 finite, |z|=inf ratio
    pts=[]
    for i,A in enumerate(arcs):
        for end,loc,L in (('a',A['a'],A['La']),('b',A['b'],A['Lb'])):
            kind,val=L
            if np.isinf(loc): typ='Pinf'
            elif abs(loc)<1e-12: typ='P0'
            elif any(abs(loc-z)<1e-9 for z in d['zer']) and abs(val)<1e-3: typ='P1'
            elif any(abs(loc-z)<1e-9 for z in d['br']): typ='BR'
            else: typ='pass'
            pts.append((i,end,typ,loc,val))
    return pts
if __name__=='__main__':
    import sys
    wh,wv=np.load(sys.argv[1]+'.npy'); d,arcs=trace(wh,wv)
    for i,A in enumerate(arcs): print(i,"(%.4g,%.4g) k%d/%d I=%.6f La=%s Lb=%s"%(A['a'],A['b'],A['k'],A['n'],A['I'],tuple(np.round(A['La'][1],4) for _ in [0]),tuple(np.round(A['Lb'][1],4) for _ in [0])))
