import numpy as np
from scipy.integrate import quad
from genE0 import analyse
def trace(wh,wv):
    d=analyse(wh,wv); rr,Pl,c=d['rr'],d['Pl'],d['c']
    sp=sorted(set([0.0]+[b for b in d['br'] if abs(b)>1e-4]+d['zer']))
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
            if np.isfinite(a) and np.isfinite(b): I=quad(g,a,b,limit=800,points=None)[0]
            elif np.isfinite(a):
                M=a+1+abs(a); I=quad(g,a,M,limit=800)[0]+quad(lambda t:g(1/t)/t**2,1e-12,1/M,limit=800)[0]
            else:
                M=b-1-abs(b); I=quad(g,M,b,limit=800)[0]+quad(lambda t:g(1/t)/t**2,1/M,-1e-12,limit=800)[0]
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
