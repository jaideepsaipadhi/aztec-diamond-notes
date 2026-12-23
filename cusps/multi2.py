"""Quasi-frozen regions and gas centre (parts of the registered claim that multi.py did not reach). Wider angle gaps, period 2x2; ALL faces classified as quasi-frozen on a fine boundary scan; q taken in the gap between two angles of one family.
Corner reached: T collapses to one of the four rhombus vertices, i.e. each Delta is 0 mod 1; the integer part is not tested mod 1, so the exact value Delta relative to the reference (0 or +-1) is printed too."""
import numpy as np, multi as Mu
from multi import *
Mu.AL=(0.,.17,0.); Mu.BE=(.33,.26); Mu.GA=(.42,.62,.42); Mu.DE=(.72,.88)
Mu.al=lambda m:(0.,.17)[(m-1)%2]; Mu.ga=lambda m:(.42,.62)[(m-1)%2]
import multi
def run(n):
    H,cr=multi.table(n,250+7*n); z=multi.data(n)[1]; c=multi.corner(n); Q=[]; gas=[]
    for i in range(0,2*n,2):
        for j in range(1,2*n,2):
            e=min(i,j,2*n-i,2*n-j)
            if e>max(3,n//4) : 
                continue
            k,q=(classify(n,i,j) if (i+j)%3==0 or e<=3 else ('',None))
            if k=='quasi-frozen': Q.append(((i,j),q.real,max(abs(md(H[i,j-1,m]-pred(z,q,c[a[0]],c[a[1]]))) for m,a in enumerate(('LD','LU','RD','RU'))),tuple(np.round(H[i,j-1],2))))
    best=None
    for i in range(n//2,3*n//2,2):
        for j in range(n//2+1-(n//2)%2,3*n//2,2):
            f,_=dF(n,i,j); g=np.real(f(np.arange(400)/400+1j*T/2)); I=np.cumsum(g); d=np.sign(np.diff(np.r_[I,I[0]])); mx=[I[a] for a in range(400) if d[a]<0 and d[a-1]>=0]; mn=[I[a] for a in range(400) if d[a]>0 and d[a-1]<=0]
            if len(mx)>=2 and (best is None or min(mx)-max(mn)>best[0]): best=(min(mx)-max(mn),i,j)
    if best: _,i,j=best; q=.013+1j*T/2; gas=((i,j),max(abs(md(H[i,j-1,m]-pred(z,q,c[a[0]],c[a[1]]))) for m,a in enumerate(('LD','LU','RD','RU'))))
    return n,cr,ratio(z,c),Q,gas
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for n,cr,f,Q,gas in ex.map(run,(12,20,28,36,48)):
            e=[x[2] for x in Q]; arcs={}
            for x in Q: arcs.setdefault(round(x[1],2),[]).append(x)
            print("n",n,"a_n^2 exact %.8f formula %.8f"%(-cr,-f),"| gas centre",gas,"| quasi-frozen faces",len(Q),"max %.1e median %.1e"%(max(e),np.median(e)) if e else '','| by gap (midpoint: count, median, typical Delta):',{k:(len(v),"%.0e"%np.median([x[2] for x in v]),tuple(float(a) for a in v[len(v)//2][3])) for k,v in arcs.items()},flush=True)
