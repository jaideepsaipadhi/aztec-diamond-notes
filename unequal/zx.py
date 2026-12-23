"""Is c-(x) < lambda(x')+d(x,x') for ALL gas points x and ALL x' of the same gas region with lambda(x')>c+(x')?  Exact c0, F_0 and h on the oval by spectral integration (signs_oval.run).
m = min over pairs of lambda(x')+d(x,x')-c-(x)  (levels relative: c-rel(x)=c-(x)-lambda(x); m = max_th (x-x').h - c-rel(x)).  Also the same with '>=' points of the A cells (control: known to be negative)."""
import numpy as np,sys
src=open('signs_oval.py').read(); i=src.index("    sc=lambda"); ns={}; exec(src[:i]+"    return F,h1,h2,x1,x2\n",ns); BM=ns['BM']; run=ns['run']
def test(s,c0,n=81,nt=256):
    F,h1,h2,px,py=run(s,c0,1024); st=1024//nt; f0,a,b=F[::st],h1[::st],h2[::st]; res=[]
    for sg in (1,-1):
        X,Y=np.meshgrid(np.linspace((sg*px).min(),(sg*px).max(),n),np.linspace((sg*py).min(),(sg*py).max(),n),indexing='ij'); X=X.ravel();Y=Y.ravel(); f=sg*f0+X[:,None]*a+Y[:,None]*b; M=(f>np.roll(f,1,1))&(f>=np.roll(f,-1,1)); m=(f<np.roll(f,1,1))&(f<=np.roll(f,-1,1)); g=M.sum(1)==2; X,Y,f,M,m=X[g],Y[g],f[g],M[g],m[g]
        cp=np.where(M,f,9e9).min(1); cm=np.where(m,f,-9e9).max(1); B=cp<0; H=X[:,None]*a+Y[:,None]*b
        def mn(sel):
            best=(9e9,None)
            if not sel.any(): return best
            for q in range(len(X)):
                v=(H[q]-H[sel]).max(1)-cm[q]; k=v.argmin()
                if v[k]<best[0]: best=(float(v[k]),(q,np.where(sel)[0][k]))
            return best
        r=mn(B); ctl=mn(~B)[0]; sc=np.ptp(f0); q=r[1]; res.append((r[0]/sc,ctl/sc,len(X),int(B.sum()),None if q is None else (round(float(cp[q[1]]/sc),4),round(float((cp[q[0]]-cm[q[0]])/sc),4),round(float(np.hypot(X[q[0]]-X[q[1]],Y[q[0]]-Y[q[1]])/np.ptp(px)),3))))
    return res
if __name__=='__main__':
    for tau in map(float,sys.argv[1:]):
        s=BM(tau); al=[];ct=[]
        for y in np.linspace(.1,.86,9):
            for xx in np.arange(6)/18+.021:
                for r in test(s,xx+.5j*y*tau):
                    if r[3]: al.append((round(r[0],5),round(xx,3),round(y,2),r[4]))
                    ct.append(r[1])
        al.sort(key=lambda t:t[0]); print("RES tau",tau,"cases with B-points",len(al),"| min over pairs, x' in B (units: oscillation of F_0):",al[:4],"| negative in",sum(v[0]<0 for v in al),"| control x' outside B: min %.3f, negative in %d of %d"%(min(ct),sum(v<0 for v in ct),len(ct)),flush=True)
