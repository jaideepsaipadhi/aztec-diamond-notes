"""Fixed macroscopic point deep in the quasi-frozen region of multi3.py (maximal exponential gap = difference of the two critical values inside the angle gap)."""
import numpy as np, multi, multi3
from multi import *
def depth(n,i,j,lo=0.,hi=.42):
    f,_=dF(n,i,j); u=lo+(hi-lo)*(np.arange(2000)+.5)/2000; v=np.real(f(u+0j)); I=np.cumsum(v)*(hi-lo)/2000; s=np.where(np.sign(v[1:])!=np.sign(v[:-1]))[0]; return min(abs(I[s[1]]-I[s[0]]),abs(I[s[2]]-I[s[1]])) if len(s)==3 else 0      # both barriers
def job(a):
    n,X,Y=a; i=int(round(X*n))*2; j=int(round(Y*n-.5))*2+1; H,_=table(n,200+6*n); z=data(n)[1]; c=corner(n); return n,(i,j),classify(n,i,j)[0],H[i,j-1],max(abs(md(H[i,j-1,m]-pred(z,.21+1e-12j,c[a[0]],c[a[1]]))) for m,a in enumerate(('LD','LU','RD','RU')))
if __name__=='__main__':
    n=200; b=max((depth(n,i,j),i/(2*n),j/(2*n)) for i in range(16,60,2) for j in range(101,300,4)); print("deepest point X=%.3f Y=%.3f rate %.4f"%(b[1],b[2],b[0]),flush=True)
    with ProcessPoolExecutor(2) as ex:
        for r in ex.map(job,[(n,b[1],b[2]) for n in (28,40,52,64,76,88)]): print("n",r[0],"face",r[1],r[2],"Delta",np.round(r[3],4).tolist(),"error %.1e"%r[4],flush=True)
